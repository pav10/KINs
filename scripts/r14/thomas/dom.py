"""Exact enumeration of cone-0 'domino triples' (class shape (2,2,2), r_0 = 1) over Thomas fields K_a.
A configuration: delta = Q(d0) = (0,mu,nu) [basis 1,phi,theta], three dominoes {v_i, v_i+d0} with
Q(v_i) = alpha_i, Q(v_i+d0) = alpha_i' cone-0 targets (p = 1), beta_i = B(v_i,d0) (p(beta_i)=0 automatically),
Delta_i = alpha_i delta - beta_i^2 >> 0 or 0, and gamma_ij = B(v_i,v_j) in O with p(gamma_ij) = 0 and
(gamma_ij delta - beta_i beta_j)^2 = Delta_i Delta_j (rank 2).  Every lattice with a cone-0 (2,2,2) class pattern
contains such a configuration (d0 = the in-class difference, signs normalised), so the enumeration is complete
for the pattern once delta runs over nu in {1,2,3}, a*nu <= mu <= 4a-1 (Lemma R1 / F4c)."""
import sys, itertools, time, json
import numpy as np
from collections import defaultdict

def good(a):
    import cypari2; pari = cypari2.Pari()
    f = pari(f"x^3-{3*a+3}*x^2+{a*(2*a+3)}*x-1"); return pari.poldisc(f) == pari.nfdisc(f)

class F:
    """K_a arithmetic on integer coordinate vectors in the basis (1, phi, theta) via power basis (1, rho, rho^2)."""
    def __init__(self, a):
        self.a = a; self.b = b = 2*a+3
        self.s1, self.s2 = a+b, a*b          # rho^3 = s1 rho^2 - s2 rho + 1
        r = np.roots([1, -(a+b), a*b, -1]).real
        r = np.sort(r)
        for _ in range(5):                    # Newton polish
            r = r - (r**3-(a+b)*r**2+a*b*r-1)/(3*r**2-2*(a+b)*r+a*b)
        self.r = r
        self.V = np.vstack([np.ones(3), r, r**2]).T   # emb = V @ powcoords
        self.Vi = np.linalg.inv(self.V)
    def topow(self, x):   # (c,m,n) -> power coords  (works on arrays [...,3])
        a = self.a; c, m, n = x[..., 0], x[..., 1], x[..., 2]
        return np.stack([c + a*m, -m - a*n, n], axis=-1)
    def frompow(self, y):
        a = self.a; x0, x1, x2 = y[..., 0], y[..., 1], y[..., 2]
        n = x2; m = -x1 - a*n; c = x0 - a*m
        return np.stack([c, m, n], axis=-1)
    def mulpow(self, x, y):
        c0 = x[..., 0]*y[..., 0]
        c1 = x[..., 0]*y[..., 1] + x[..., 1]*y[..., 0]
        c2 = x[..., 0]*y[..., 2] + x[..., 1]*y[..., 1] + x[..., 2]*y[..., 0]
        c3 = x[..., 1]*y[..., 2] + x[..., 2]*y[..., 1]
        c4 = x[..., 2]*y[..., 2]
        # rho^4 = s1 rho^3 - s2 rho^2 + rho
        c3 = c3 + self.s1*c4; c2 = c2 - self.s2*c4; c1 = c1 + c4
        c2 = c2 + self.s1*c3; c1 = c1 - self.s2*c3; c0 = c0 + c3
        return np.stack([c0, c1, c2], axis=-1)
    def mul(self, x, y):
        return self.frompow(self.mulpow(self.topow(x), self.topow(y)))
    def emb(self, x):
        return self.topow(np.asarray(x, dtype=float)) @ self.V.T

def exact_tp(Fa, x):
    """exact total positivity (x != 0): trace, second elementary symmetric function and norm all > 0"""
    xp = [int(z) for z in Fa.topow(np.array(x, dtype=object))]
    def mulp(u, v):
        c = [0]*5
        for s_ in range(3):
            for t_ in range(3): c[s_+t_] += u[s_]*v[t_]
        for d_ in (4, 3):
            k = c[d_]; c[d_] = 0; c[d_-1] += k*Fa.s1; c[d_-2] -= k*Fa.s2; c[d_-3] += k
        return c[:3]
    M_ = [mulp(xp, e) for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    tr = sum(M_[i][i] for i in range(3))
    s2 = sum(M_[i][i]*M_[j][j]-M_[i][j]*M_[j][i] for i in range(3) for j in range(i+1, 3))
    det = (M_[0][0]*(M_[1][1]*M_[2][2]-M_[1][2]*M_[2][1]) - M_[0][1]*(M_[1][0]*M_[2][2]-M_[1][2]*M_[2][0])
           + M_[0][2]*(M_[1][0]*M_[2][1]-M_[1][1]*M_[2][0]))
    return tr > 0 and s2 > 0 and det > 0

def targets0(a):
    out = []
    for m in range(0, a):
        for n in (range(0, a+3) if m == 0 else range(1, a+4)):
            out.append((1, m, n))
    return out

PRIMES = None
PAIRS = []
def charprimes(a, k=40):
    out = []; p = 2001
    while len(out) < k:
        p += 2
        if any(p % q == 0 for q in range(3, int(p**.5)+1, 2)): continue
        for r in range(p):
            if (r*(r-a)*(r-2*a-3)-1) % p == 0: out.append((p, r)); break
    return out

def legendre_sig(Fa, Dpow, cps):
    """Dpow: int array [N,3] power coords; returns tuple-able array of Legendre symbols (0 if divisible)"""
    sig = []
    for p, r in cps:
        v = (Dpow[:, 0] + Dpow[:, 1]*r + Dpow[:, 2]*(r*r % p)) % p
        e = np.array([pow(int(x), (p-1)//2, p) if x else 0 for x in v])
        sig.append(np.where(e == 1, 1, np.where(e == 0, 0, -1)))
    return np.stack(sig, axis=1)

def enumerate_configs(a, nus=(1, 2, 3), verbose=True, deltas=None):
    Fa = F(a); b = Fa.b
    T = np.array(targets0(a), dtype=np.int64); nT = len(T)
    Te = Fa.emb(T)
    cps = charprimes(a)
    configs = []
    stats = defaultdict(int)
    for nu in nus:
        for mu in range(a*nu, 4*a):
            if deltas is not None and (0, mu, nu) not in deltas: continue
            delta = np.array([0, mu, nu], dtype=np.int64); de = Fa.emb(delta)
            if not (de > 0).all(): continue
            # all ordered pairs (alpha, alpha') with parity
            I, J = np.meshgrid(np.arange(nT), np.arange(nT), indexing='ij'); I = I.ravel(); J = J.ravel()
            dm = T[J, 1] - T[I, 1] - mu; dn = T[J, 2] - T[I, 2] - nu
            ok = (dm % 2 == 0) & (dn % 2 == 0)
            I, J, dm, dn = I[ok], J[ok], dm[ok], dn[ok]
            beta = np.stack([np.zeros_like(dm), dm//2, dn//2], axis=1)
            be = Fa.emb(beta)
            De = Te[I]*de - be**2
            tol1 = 1e-12*(np.abs(Te[I]*de) + be**2) + 1e-9
            ok = (De > -tol1).all(axis=1)
            I, J, beta, be, De = I[ok], J[ok], beta[ok], be[ok], De[ok]
            if len(I) == 0: continue
            # exact Delta
            Dl = Fa.mul(T[I], np.broadcast_to(delta, T[I].shape)) - Fa.mul(beta, beta)
            Dp = Fa.topow(Dl)
            zero = (Dl == 0).all(axis=1)
            # exact total positivity of nonzero Delta: all embeddings > 0 (numeric, margin); recheck tiny ones
            De2 = Fa.emb(Dl)
            scale = 1e-12*(np.abs(Dp.astype(float)) @ np.abs(Fa.V).T) + 1e-9
            pos = (De2 > scale).all(axis=1)
            border = ~pos & ~((Dl == 0).all(axis=1)) & (De2 > -scale).all(axis=1)
            for t in np.nonzero(border)[0]:
                if exact_tp(Fa, Dl[t]): pos[t] = True; stats['border_tp'] += 1
            keep = zero | pos
            I, J, beta, be, Dl, Dp, zero = I[keep], J[keep], beta[keep], be[keep], Dl[keep], Dp[keep], zero[keep]
            stats['dominoes'] += len(I)
            sig = legendre_sig(Fa, Dp, cps)
            # exact fallback for numerically borderline Delta (dropped by the numeric test above)
            wildmask = zero | (sig == 0).any(axis=1)
            De = Fa.emb(Dl)
            sq = np.sqrt(np.maximum(De, 0))
            PI = []; PJ = []
            nz = np.nonzero(~wildmask)[0]
            if len(nz):
                keys, inv = np.unique(sig[nz], axis=0, return_inverse=True)
                inv = inv.ravel()
                order = np.argsort(inv, kind='stable'); sinv = inv[order]
                bounds = np.flatnonzero(np.diff(sinv)) + 1
                for grp in np.split(nz[order], bounds):
                    if len(grp) < 2: continue
                    XI, XJ = np.triu_indices(len(grp), 1)
                    PI.append(grp[XI]); PJ.append(grp[XJ])
            W = np.nonzero(wildmask)[0]
            if len(W):
                S8 = sig.astype(np.int8)
                for w in W:
                    comp = ((S8 * S8[w]) >= 0).all(axis=1)
                    comp[w] = False
                    comp[W[W < w]] = False      # wild-wild pairs once
                    js = np.nonzero(comp)[0]
                    PI.append(np.minimum(js, w)); PJ.append(np.maximum(js, w))
            if not PI: continue
            PI = np.concatenate(PI); PJ = np.concatenate(PJ)
            pairs = {}
            EPS = np.array(list(itertools.product((1, -1), repeat=3)), dtype=float)
            for ch in range(0, len(PI), 500000):
                ii, jj = PI[ch:ch+500000], PJ[ch:ch+500000]
                bb = be[ii]*be[jj]; ss = sq[ii]*sq[jj]
                for eps in EPS:
                    ge = (bb + eps*ss)/de
                    gp = ge @ Fa.Vi.T
                    gr = np.round(gp)
                    okk = np.abs(gp-gr).max(axis=1) < 0.1
                    okk &= (gr[:, 0] + a*gr[:, 1] + a*a*gr[:, 2]) == 0
                    for t_ in np.nonzero(okk)[0]:
                        i, j = int(ii[t_]), int(jj[t_])
                        g = Fa.frompow(gr[t_].astype(np.int64))
                        if g[0] != 0: continue
                        lhs = Fa.mul(g, delta) - Fa.mul(beta[i], beta[j])
                        if (Fa.mul(lhs, lhs) == Fa.mul(Dl[i], Dl[j])).all():
                            w_ = (tuple(int(z) for z in eps), tuple(int(z) for z in g))
                            if w_ in pairs.get((i, j), []): continue
                            pairs.setdefault((i, j), []).append(w_)
                            PAIRS.append(((0, mu, nu), tuple(map(int, T[I[i]])), tuple(map(int, T[J[i]])), tuple(map(int, beta[i])),
                                      tuple(map(int, T[I[j]])), tuple(map(int, T[J[j]])), tuple(map(int, beta[j])), w_[1]))
            stats['pairs'] += len(pairs)
            adj = defaultdict(set)
            for (x_, s_) in pairs: adj[x_].add(s_); adj[s_].add(x_)
            for x_ in adj:
                for s_ in adj[x_]:
                    if s_ <= x_: continue
                    for t_ in adj[x_] & adj[s_]:
                        if t_ <= s_: continue
                        for e12, g12 in pairs[(x_, s_)]:
                            for e13, g13 in pairs[(x_, t_)]:
                                e23 = tuple(u*v for u, v in zip(e12, e13))
                                for e, g23 in pairs[(s_, t_)]:
                                    if e == e23:
                                        configs.append(dict(a=a, delta=(0, mu, nu),
                                            alpha=[tuple(int(z) for z in T[I[q]]) for q in (x_, s_, t_)],
                                            alpha2=[tuple(int(z) for z in T[J[q]]) for q in (x_, s_, t_)],
                                            beta=[tuple(int(z) for z in beta[q]) for q in (x_, s_, t_)],
                                            gamma=[g12, g13, g23]))
    stats['configs'] = len(configs)
    return configs, dict(stats)

if __name__ == '__main__':
    for a in map(int, sys.argv[1:]):
        if not good(a): print('a', a, 'not good'); continue
        t0 = time.time()
        cf, st = enumerate_configs(a)
        print('a', a, st, 'time', round(time.time()-t0, 1), flush=True)
        with open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), f"cfg_{a}.jsonl"), 'w') as fh:
            for c in cf: fh.write(json.dumps(c)+'\n')
