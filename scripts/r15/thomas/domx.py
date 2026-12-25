"""EXACT enumeration of cone-0 domino pairs over Thomas fields K_a (replaces the float prefilter of dom.py).

Same objects as scripts/r14/thomas/dom.py:
  delta = Q(d) = (0,mu,nu), nu in {1,2,3}, a*nu <= mu <= 4a-1 (basis 1, phi, theta);
  domino: ordered pair of cone-0 targets (alpha, alpha'), beta = (alpha'-alpha-delta)/2 integral,
          Delta = alpha*delta - beta^2 totally positive or 0;
  pair:   dominoes i, j (i = j allowed!) and gamma in O with p(gamma) = 0, (gamma delta - beta_i beta_j)^2 = Delta_i Delta_j.
Every decision is exact or rigorously conservative:
  * Delta: float embeddings with a PROVED error bound (proofs.txt, Lemma E): a candidate is rejected only if some
    embedding is < -E, accepted as totally positive only if all embeddings are > +E; everything else is decided by
    exact integer characteristic-polynomial signs (or exact zero test).
  * pairs: grouped by exact Delta value; distinct values only compared when their Legendre signatures at 40
    degree-1 primes agree wherever both are nonzero (a necessary condition for Delta_i Delta_j to be a square);
    lambda = sqrt(Delta_i Delta_j) is exact (equal values: lambda = Delta; distinct values: PARI nfroots);
    gamma = (beta_i beta_j +- lambda)/delta tested exactly in O via the integer adjugate of the multiplication matrix.
  * Delta_i = 0: lambda = 0, gamma = beta_i beta_j / delta, tested against every domino j.
"""
import sys, time, json, itertools
import numpy as np
from collections import defaultdict
import mpmath
import cypari2
pari = cypari2.Pari()
pari.allocatemem(2*10**8, silent=True)

U = 2.0**-53

def good(a):
    f = pari(f"x^3-{3*a+3}*x^2+{a*(2*a+3)}*x-1"); return pari.poldisc(f) == pari.nfdisc(f)

def targets0(a):
    out = []
    for m in range(0, a):
        for n in (range(0, a+3) if m == 0 else range(1, a+4)):
            out.append((1, m, n))
    return out

class Fld:
    def __init__(self, a):
        self.a = a; self.b = b = 2*a+3
        mpmath.mp.dps = 60
        f = lambda x: x*(x-a)*(x-b) - 1
        r1 = mpmath.findroot(f, mpmath.mpf(1)/(a*b)); r2 = mpmath.findroot(f, mpmath.mpf(a)); r3 = mpmath.findroot(f, mpmath.mpf(b))
        rs = [r1, r2, r3]
        assert all(abs(f(r)) < mpmath.mpf(10)**-50 for r in rs) and r1 < r2 < r3
        self.phi = np.array([float(a - r) for r in rs])          # |fl - true| <= u |true|
        self.theta = np.array([float(r*(r-a)) for r in rs])
        self.pol = pari(f"y^3-{3*a+3}*y^2+{a*b}*y-1")
        self.nf = pari.nfinit(self.pol)
        # multiplication matrix columns x*1, x*phi, x*theta in basis (1,phi,theta) -- verified in selftest()
    def mul1(self, x, y):
        """exact product of (c,m,n) vectors; works elementwise on object/int arrays [...,3]"""
        a, b = self.a, self.b
        c, m, n = x[..., 0], x[..., 1], x[..., 2]
        # x*phi, x*theta
        xp = (-n, c + a*m, m - (a+3)*n)
        xt = (-m + (2*a+3)*n, -n, c + a*m - b*m + b*(a+3)*n)
        y0, y1, y2 = y[..., 0], y[..., 1], y[..., 2]
        return np.stack([c*y0 + xp[0]*y1 + xt[0]*y2, m*y0 + xp[1]*y1 + xt[1]*y2, n*y0 + xp[2]*y1 + xt[2]*y2], axis=-1)
    def mulmat(self, x):
        """3x3 integer multiplication matrix of x (python ints): column k = x * basis_k"""
        a, b = self.a, self.b; c, m, n = x
        return [[c, -n, -m + (2*a+3)*n], [m, c + a*m, -n], [n, m - (a+3)*n, c + a*m - b*m + b*(a+3)*n]]
    def topari(self, x):
        rho = pari.Mod(pari('y'), self.pol); phi = self.a - rho; th = rho*(rho - self.a)
        return int(x[0]) + int(x[1])*phi + int(x[2])*th
    def frompari(self, z):
        L = pari.lift(z); c0, c1, c2 = [int(pari.polcoef(L, i, 'y')) for i in range(3)]
        a = self.a  # c0 + c1 rho + c2 rho^2 ; rho = a - phi, rho^2 = a rho + theta
        # rho^2 = theta + a*rho ; rho = a - phi
        n = c2; rr = c1 + a*c2   # coefficient of rho
        return (c0 + a*rr, -rr, n)
    def selftest(self):
        rng = np.random.default_rng(1)
        for _ in range(200):
            x = tuple(int(t) for t in rng.integers(-50, 50, 3)); y = tuple(int(t) for t in rng.integers(-50, 50, 3))
            z = self.mul1(np.array(x, dtype=object), np.array(y, dtype=object))
            assert tuple(int(t) for t in z) == self.frompari(self.topari(x)*self.topari(y)), (x, y)
            assert self.frompari(self.topari(x)) == x
    def emb_bound(self, x):
        """float embeddings s_i and A_i = |c| + |m||phi_i| + |n||theta_i| of integer arrays [N,3] -> [N,3]"""
        xf = x.astype(float)
        c, m, n = xf[:, :1], xf[:, 1:2], xf[:, 2:3]
        s = c + m*self.phi[None, :] + n*self.theta[None, :]
        A = np.abs(c) + np.abs(m)*np.abs(self.phi)[None, :] + np.abs(n)*np.abs(self.theta)[None, :]
        return s, A

def exact_tp_arr(Fa, X):
    """exact total positivity of the rows of X (object array [N,3], nonzero rows): char poly sign test"""
    if len(X) == 0: return np.zeros(0, dtype=bool)
    X = X.astype(object)
    e = [np.broadcast_to(np.array(v, dtype=object), X.shape) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    cols = [Fa.mul1(X, E) for E in e]          # cols[k][:, i] = entry (i,k)
    M = [[cols[k][:, i] for k in range(3)] for i in range(3)]
    tr = M[0][0] + M[1][1] + M[2][2]
    e2 = (M[0][0]*M[1][1] - M[0][1]*M[1][0]) + (M[0][0]*M[2][2] - M[0][2]*M[2][0]) + (M[1][1]*M[2][2] - M[1][2]*M[2][1])
    det = (M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
           + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]))
    return np.array([(t > 0) and (s > 0) and (d > 0) for t, s, d in zip(tr, e2, det)], dtype=bool)

def charprimes(a, k=40):
    out = []; p = 2001
    while len(out) < k:
        p += 2
        if any(p % q == 0 for q in range(3, int(p**.5)+1, 2)): continue
        for r in range(p):
            if (r*(r-a)*(r-2*a-3)-1) % p == 0: out.append((p, r)); break
    return out

def legendre(a, X, cps):
    """Legendre symbols of (c,m,n) rows at degree-1 primes (p, rho = r): phi = a - r, theta = r(r-a)"""
    sig = []
    for p, r in cps:
        ph = (a - r) % p; th = (r*(r - a)) % p
        v = (X[:, 0] % p + (X[:, 1] % p)*ph + (X[:, 2] % p)*th) % p
        e = np.array([pow(int(z), (p-1)//2, p) if z else 0 for z in v])
        sig.append(np.where(e == 1, 1, np.where(e == 0, 0, -1)))
    return np.stack(sig, axis=1).astype(np.int8)

class Divider:
    """exact test x/delta in O with c-coordinate 0, x integer array [N,3]"""
    def __init__(self, Fa, delta):
        Mm = Fa.mulmat(delta)
        self.N = int(pari.matdet(pari.matrix(3, 3, [z for r in Mm for z in r])))
        adj = pari.matadjoint(pari.matrix(3, 3, [z for r in Mm for z in r]))
        self.adj = np.array([[int(adj[i, j]) for j in range(3)] for i in range(3)], dtype=object)
        self.adj64 = self.adj.astype(np.int64); self.amax = int(np.abs(self.adj64).max())
    def __call__(self, X):
        """X: int64 or object [N,3]; returns (mask, gamma rows)"""
        if X.dtype != object and int(np.abs(X).max(initial=0))*self.amax*3 < 2**62:
            Y = X @ self.adj64.T
        else:
            Y = X.astype(object) @ self.adj.T
        ok = np.ones(len(X), dtype=bool)
        for k in range(3): ok &= (Y[:, k] % self.N == 0)
        G = Y // self.N if Y.dtype != object else np.array([[int(z) // self.N for z in r] for r in Y], dtype=object)
        ok &= (G[:, 0] == 0)
        return ok, G

def dominoes(Fa, T, delta, stats):
    a = Fa.a; nT = len(T)
    Ts, TA = Fa.emb_bound(T)
    ds, dA = Fa.emb_bound(np.array([delta], dtype=np.int64)); ds, dA = ds[0], dA[0]
    I, J = np.meshgrid(np.arange(nT), np.arange(nT), indexing='ij'); I = I.ravel(); J = J.ravel()
    dm = T[J, 1] - T[I, 1] - delta[1]; dn = T[J, 2] - T[I, 2] - delta[2]
    ok = (dm % 2 == 0) & (dn % 2 == 0)
    I, J, dm, dn = I[ok], J[ok], dm[ok], dn[ok]
    beta = np.stack([np.zeros_like(dm), dm//2, dn//2], axis=1)
    bs, bA = Fa.emb_bound(beta)
    De = Ts[I]*ds[None, :] - bs*bs
    E = 1e-13*(TA[I]*dA[None, :] + bA*bA)            # Lemma E: |De - true| <= 10.4 u (...) < E
    rej = (De < -E).any(axis=1)
    acc = (De > E).all(axis=1)
    bor = ~rej & ~acc
    stats['candidates'] += len(I); stats['border'] += int(bor.sum())
    Dl = Fa.mul1(T[I[bor | acc]].astype(np.int64), np.broadcast_to(np.array(delta, dtype=np.int64), (int((bor | acc).sum()), 3))) \
        - Fa.mul1(beta[bor | acc], beta[bor | acc])
    keepidx = np.nonzero(bor | acc)[0]
    accsub = acc[keepidx]; borsub = bor[keepidx]
    zero = (Dl == 0).all(axis=1)
    good_ = accsub.copy()
    bi = np.nonzero(borsub & ~zero)[0]
    if len(bi): good_[bi] = exact_tp_arr(Fa, Dl[bi])
    good_ |= zero
    assert not (accsub & zero).any()
    sel = keepidx[good_]
    stats['dominoes'] += len(sel); stats['zeroDelta'] += int(zero[good_].sum())
    return I[sel], J[sel], beta[sel], Dl[good_]

def pairs_for_delta(Fa, T, delta, cps, stats):
    I, J, beta, Dl = dominoes(Fa, T, delta, stats)
    n = len(I)
    if n == 0: return I, J, beta, Dl, []
    div = Divider(Fa, delta)
    out = []   # (i, j, gamma)
    def test(ii, jj, lam):
        """ii, jj index arrays; lam: (3,) python-int vector or None (=0); both signs"""
        X = Fa.mul1(beta[ii], beta[jj])
        sgns = (1, -1) if lam is not None else (1,)
        for sg in sgns:
            Y = X if lam is None else X + sg*np.array(lam, dtype=object if max(abs(int(z)) for z in lam) > 2**40 else np.int64)[None, :]
            ok, G = div(Y)
            for t in np.nonzero(ok)[0]:
                out.append((int(ii[t]), int(jj[t]), tuple(int(z) for z in G[t])))
    zero = (Dl == 0).all(axis=1)
    Z = np.nonzero(zero)[0]
    allidx = np.arange(n)
    for z in Z:                                   # Delta_z = 0: lambda = 0, partner any j (incl. z)
        test(np.full(n, z), allidx, None)
    NZ = np.nonzero(~zero)[0]
    if len(NZ):
        keys = defaultdict(list)
        for t in NZ: keys[tuple(int(x) for x in Dl[t])].append(t)
        vals = list(keys.keys()); V = np.array(vals, dtype=np.int64)
        stats['distinctDelta'] += len(vals)
        # same value: lambda = Delta (Delta*Delta), pairs i <= j
        for v, idx in keys.items():
            idx = np.array(idx)
            XI, XJ = np.triu_indices(len(idx), 0)
            test(idx[XI], idx[XJ], v)
        # distinct values with compatible Legendre signatures
        sig = legendre(Fa.a, V, cps)
        wild = (sig == 0).any(axis=1)
        cand = set()
        grp = defaultdict(list)
        for k in np.nonzero(~wild)[0]: grp[sig[k].tobytes()].append(int(k))
        for g in grp.values():
            for x, y in itertools.combinations(g, 2): cand.add((x, y))
        for w in np.nonzero(wild)[0]:
            comp = ((sig.astype(np.int16)*sig[w]) >= 0).all(axis=1)
            for k in np.nonzero(comp)[0]:
                if k != w: cand.add((min(int(k), int(w)), max(int(k), int(w))))
        stats['valuepairs'] += len(cand)
        for x, y in cand:
            prod = Fa.mul1(np.array(vals[x], dtype=object), np.array(vals[y], dtype=object))
            r = pari.nfroots(Fa.nf, pari('x^2') - pari.lift(Fa.topari(prod)))
            if len(r) == 0: continue
            stats['sqrtpairs'] += 1
            lam = Fa.frompari(pari.Mod(pari.lift(r[0]), Fa.pol))
            assert tuple(Fa.mul1(np.array(lam, dtype=object), np.array(lam, dtype=object))) == tuple(prod)
            ix = np.array(keys[vals[x]]); iy = np.array(keys[vals[y]])
            XI, XJ = np.meshgrid(ix, iy, indexing='ij')
            test(XI.ravel(), XJ.ravel(), lam)
    return I, J, beta, Dl, out

def enumerate_pairs(a, verbose=False):
    Fa = Fld(a); Fa.selftest()
    T = np.array(targets0(a), dtype=np.int64)
    cps = charprimes(a)
    stats = defaultdict(int); PAIRS = []; configs = []
    for nu in (1, 2, 3):
        for mu in range(a*nu, 4*a):
            delta = (0, mu, nu)
            if not exact_tp_arr(Fa, np.array([delta], dtype=object))[0]: continue
            stats['deltas'] += 1
            I, J, beta, Dl, out = pairs_for_delta(Fa, T, delta, cps, stats)
            seen = set(); prs = defaultdict(list)
            for i, j, g in out:
                key = (i, j, g)
                if key in seen: continue
                seen.add(key); prs[(i, j)].append(g)
                PAIRS.append((delta, tuple(map(int, T[I[i]])), tuple(map(int, T[J[i]])), tuple(map(int, beta[i])),
                              tuple(map(int, T[I[j]])), tuple(map(int, T[J[j]])), tuple(map(int, beta[j])), g))
            stats['pairs'] += len(seen)
            configs += triples(Fa, delta, T, I, J, beta, Dl, prs)
    stats['configs'] = len(configs)
    return PAIRS, configs, dict(stats)

def triples(Fa, delta, T, I, J, beta, Dl, prs):
    """(2,2,2) configurations: three dominoes, pairwise paired, with an exactly consistent rank-2 Gram of (v1,v2,v3,d)"""
    adj = defaultdict(set)
    for (i, j) in prs:
        if i != j: adj[i].add(j); adj[j].add(i)
    out = []
    K = lambda x: Fa.topari(x)
    for x in adj:
        for y in adj[x]:
            if y <= x: continue
            for z in adj[x] & adj[y]:
                if z <= y: continue
                for g12 in prs.get((x, y), []) + prs.get((y, x), []):
                    for g13 in prs.get((x, z), []) + prs.get((z, x), []):
                        for g23 in prs.get((y, z), []) + prs.get((z, y), []):
                            al = [K(T[I[q]]) for q in (x, y, z)]; be = [K(beta[q]) for q in (x, y, z)]
                            g = {(0, 1): K(g12), (0, 2): K(g13), (1, 2): K(g23)}
                            G = pari.matrix(4, 4, [0]*16)
                            for s in range(3):
                                G[s, s] = al[s]; G[s, 3] = G[3, s] = be[s]
                            for (s, t), v in g.items(): G[s, t] = G[t, s] = v
                            G[3, 3] = K(delta)
                            if pari.matrank(pari.lift(G) if False else G) <= 2:
                                out.append(dict(delta=delta, dominoes=[(tuple(map(int, T[I[q]])), tuple(map(int, T[J[q]]))) for q in (x, y, z)],
                                                gamma=[g12, g13, g23]))
    return out

if __name__ == '__main__':
    for a in map(int, sys.argv[1:]):
        if not good(a): print('a', a, 'not good'); continue
        t0 = time.time()
        P, cf, st = enumerate_pairs(a)
        print('a', a, st, 'time', round(time.time()-t0, 1), flush=True)
        with open(f"pairsx_{a}.json", 'w') as fh: json.dump(dict(pairs=P, configs=cf, stats=st), fh)
