"""GRH-free certificate: explicit classical binary O_K-lattice L = (B0^{-1}, gamma0*N_{E/K}) over K_a
with explicit vectors z_i, gamma0*N(z_i) = gamma_i (Tinkova indecomposables), in pairwise distinct square classes.
PARI's class group is used only to FIND the data; every check below is exact arithmetic."""
import sys, json
from collections import defaultdict
from model import model, th, pari
def run(a):
    out, D = model(a, want_bnf=True, bnfflag=1)
    K, U, cls, info, I, bnf, cyc = D['K'], D['U'], D['cls'], D['info'], D['I'], D['bnf'], D['cyc']
    nI = len(I); elts = D['elts']; P = bnf.nf_get_pol()
    byc = defaultdict(set)
    for X, S in U[()].items():
        for c in S: byc[c].add(X)
    c = max(byc, key=lambda c: len(byc[c]))
    # members: one representative target per square class, with an integral ideal in class c of norm gamma O
    toE = lambda e: pari.Mod(pari.subst(pari.lift(e), 'y', pari('-x^2')), P)
    conj = lambda w: pari.Mod(pari.subst(pari.lift(w), 'x', pari('-x')), P)
    def toK(w):   # even polynomial in x -> K element
        L = pari.lift(w); assert all(pari.polcoef(L, 2*k+1, 'x') == 0 for k in range(3))
        return sum(pari.polcoef(L, 2*k, 'x') * (-K.rho)**k for k in range(3))
    def ideal_in_class(g):
        # enumerate integral ideals of norm g O_K (no inert odd part) and return one in class c
        fa = pari.idealfactor(K.nf, pari.lift(g)); choices = [[]]
        for r in range(fa.nrows()):
            pr = fa[r, 0]; e = int(fa[r, 1]); p = int(pr[0])
            pi = toE(pari.nfbasistoalg(K.nf, pr[1]))
            ab = [Q for Q in pari.idealprimedec(bnf, p) if pari.idealval(bnf, pari.idealhnf(bnf, p, pi), Q) > 0]
            if len(ab) == 2: opts = [[(ab[0], i), (ab[1], e-i)] for i in range(e+1)]
            elif int(ab[0][2]) == 2: opts = [[(ab[0], e)]]
            else: opts = [[(ab[0], e//2)]]
            choices = [ch + o for ch in choices for o in opts]
        for ch in choices:
            J = pari.idealhnf(bnf, 1)
            for Q, k in ch: J = pari.idealmul(bnf, J, pari.idealpow(bnf, Q, k))
            v = pari.bnfisprincipal(bnf, J, 0)
            if tuple(int(v[i]) % cyc[i] for i in range(len(cyc))) == c: return J
        return None
    mem = {}
    for i in range(2*nI):
        X = cls[i]
        if X in byc[c] and X not in mem and info[i % nI][0] == () and c in info[i % nI][1]:
            mem[X] = i
    idxs = list(mem.values()); g0 = elts[idxs[0]]
    B0 = ideal_in_class(g0)
    Linv = pari.idealinv(bnf, B0)
    sq = toE(K.rho)  # = -x^2 ; sqrt(-rho) = x
    xs = pari.Mod(pari('x'), P)
    wit = []
    for i in idxs:
        g = elts[i]; Bi = ideal_in_class(g)
        r = pari.bnfisprincipal(bnf, pari.idealmul(bnf, Bi, Linv), 1)   # Bi * B0^{-1} = (z)
        assert all(int(t) % cc == 0 for t, cc in zip(r[0], cyc))
        z = pari.Mod(pari.nfbasistoalg(bnf, r[1]).lift(), P) if True else None
        u = toK(z*conj(z)) * g0 / g        # totally positive unit
        assert abs(int(pari.norm(u))) == 1
        k = 0 if K.issq(u) else 1
        t = pari.nfroots(K.nf, pari('x^2') - pari.lift(u / K.rho**k))
        t = pari.Mod(pari.nfbasistoalg(K.nf, t[0]).lift() if False else t[0], K.pol)
        z = z / (toE(t) * xs**k)
        wit.append((i, z))
    # ---- exact checks ----
    zb = [pari.Mod(pari.nfbasistoalg(bnf, Linv[j]).lift(), P) for j in range(6)]   # Z-basis of B0^{-1}
    def B(z, w): return toK(z*conj(w) + w*conj(z)) * g0 / 2
    integral = all(pari.denominator(pari.lift(B(zb[i], zb[j]))) == 1 for i in range(6) for j in range(6))
    okmod = all(pari.denominator(pari.lift(pari.matsolve(Linv, pari.nfalgtobasis(bnf, pari.lift(xs*zz))))) == 1 for zz in zb)  # x-stable => O_E-module => O_K-module
    res = []
    for i, z in wit:
        inL = pari.denominator(pari.matsolve(Linv, pari.nfalgtobasis(bnf, pari.lift(z)))) == 1
        val = toK(z*conj(z)) * g0
        res.append(bool(inL and val == elts[i]))
    tg = [elts[i] for i, _ in wit]
    distinct = all(not K.issq(tg[p]*tg[q]) for p in range(len(tg)) for q in range(p))
    W=[]
    for i,z in wit:
        w=toE(g0)*z; X=toK((w+conj(w))/2); Y=toK((w-conj(w))/(2*xs*xs)*xs) if False else toK((w-conj(w))*xs/(2*xs*xs))
        W.append((str(pari.lift(X)),str(pari.lift(Y))))
    return dict(W=W, a=a, s_claim=len(byc[c]), classical=bool(integral), module=bool(okmod), witnesses_ok=all(res), nwit=len(res),
                distinct_sq=bool(distinct), tinkova_idx=[(i >= nI, divmod(i % nI, a)[::-1]) for i, _ in wit])
if __name__ == '__main__':
    for a in map(int, sys.argv[1:]): print(json.dumps(run(a)), flush=True)
