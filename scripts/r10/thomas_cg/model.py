"""R2-style model over E = K_a(sqrt(-rho)) for Thomas fields b = 2a+3.
N_2^rho(K) = max_{n0,c} n_{n0}(c), n_{n0}(c) = #{square classes X of indecomposables :
  some g in X (mod U^2, g in I u rho I) has n0(g) = n0 and c in C(g)},
C(g) = classes of integral O_E-ideals B with N_{E/K} B = g n0(g)^{-1},
n0(g) = product of primes of K inert in E with odd valuation in g."""
import sys, os, time, json
sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/thomas")); sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts"))
import th
from th import pari
from collections import Counter, defaultdict

def hK_of(f):
    try: return int(pari.bnfinit(f).bnf_get_no())
    except Exception: return int(pari.bnfinit(f, 1).bnf_get_no())

def model(a, want_bnf=False, bnfflag=0, verbose=False):
    t0 = time.time()
    K = th.Field(a); b = K.b
    I = th.tinkova(K)
    elts = I + [K.rho*x for x in I]
    cls, reps = th.square_classes(K, elts)
    t1 = time.time()
    P = pari(f"x^2*(x^2+{a})*(x^2+{b})+1")
    xE = pari.Mod(pari('x'), P)
    try:
        bnf = pari.bnfinit(P, bnfflag)
    except Exception:
        try: bnf = pari.bnfinit(P, 1)
        except Exception: bnf = pari.bnfinit(P, 0, [0.5, 0.5])
    cyc = [int(c) for c in bnf.bnf_get_cyc()]
    hE = 1
    for c in cyc: hE *= c
    nfK = K.nf
    t2 = time.time()
    toE = lambda polK: pari.subst(pari.lift(polK), 'y', -xE**2)
    prcache = {}
    def cl(Pr):
        v = pari.bnfisprincipal(bnf, Pr, 0)
        return tuple(int(v[i]) % cyc[i] for i in range(len(cyc)))
    def prim_info(pr):
        key = (int(pr[0]), str(pr[1]))
        if key in prcache: return prcache[key]
        p = int(pr[0]); fK = int(pr[3])
        pi = toE(pari.nfbasistoalg(nfK, pr[1]))
        ab = [Q for Q in pari.idealprimedec(bnf, p) if pari.idealval(bnf, pari.idealhnf(bnf, p, pi), Q) > 0]
        # determine type
        if len(ab) == 2: typ = 'split'; data = (cl(ab[0]), cl(ab[1]))
        else:
            Q = ab[0]; e = int(Q[2])
            if e == 2: typ = 'ram'; data = (cl(Q),)
            else: typ = 'inert'; data = (cl(Q),)
        prcache[key] = (typ, data, key)
        return prcache[key]
    def add(x, y): return tuple((x[i]+y[i]) % cyc[i] for i in range(len(cyc)))
    def mul(x, k): return tuple((k*x[i]) % cyc[i] for i in range(len(cyc)))
    zero = tuple(0 for _ in cyc)
    info = {}   # index in I -> (n0 key, set of classes)
    for idx, g in enumerate(I):
        fa = pari.idealfactor(nfK, pari.lift(g))
        S = {zero}; n0 = []
        for r in range(fa.nrows()):
            pr = fa[r, 0]; e = int(fa[r, 1])
            typ, data, key = prim_info(pr)
            if typ == 'split':
                opts = {add(mul(data[0], i), mul(data[1], e-i)) for i in range(e+1)}
            elif typ == 'ram':
                opts = {mul(data[0], e)}
            else:
                if e % 2: n0.append(key)
                opts = {mul(data[0], e//2)}
            S = {add(s, o) for s in S for o in opts}
        info[idx] = (tuple(sorted(n0)), S)
    nI = len(I)
    # square class X -> per n0 union of classes
    U = defaultdict(lambda: defaultdict(set))
    for i in range(len(elts)):
        n0, S = info[i % nI]
        U[n0][cls[i]] |= S
    res = {}
    for n0, d in U.items():
        cnt = Counter()
        for X, S in d.items():
            for c in S: cnt[c] += 1
        best = cnt.most_common(1)[0]
        res[n0] = (best[1], best[0], len(d))
    nO = res.get((), (0, None, 0))
    out = dict(a=a, kappa=len(reps), nI=nI, cyc=cyc, hE=hE, hK=hK_of(K.pol),
               max_nO=nO[0], argmax=nO[1], max_all=max(v[0] for v in res.values()),
               n0_groups={str(k): v[0] for k, v in res.items() if k != ()},
               t_sq=round(t1-t0,1), t_bnf=round(t2-t1,1), t_tot=round(time.time()-t0,1))
    if want_bnf:
        return out, dict(K=K, I=I, elts=elts, cls=cls, info=info, U=U, bnf=bnf, cyc=cyc)
    return out

if __name__ == '__main__':
    for a in map(int, sys.argv[1:]):
        print(json.dumps(model(a)), flush=True)
