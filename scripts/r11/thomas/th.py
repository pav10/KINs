"""Thomas family b=2a+3 toolkit: field, indecomposables (Tinkova), square classes, lattices, s_box."""
import sys, os, itertools
from fractions import Fraction as F
from math import lcm, isqrt
import cypari2
pari = cypari2.Pari()
pari.allocatemem(4*10**8, silent=True)
sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts"))
os.environ.setdefault('SAILS_PATH', __import__("os").environ.get("SAILS_PATH", __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "..", "sails")))

class Field:
    def __init__(self, a, b=None):
        self.a = a; self.b = b = (2*a+3 if b is None else b)
        self.pol = pari(f"y^3 - {a+b}*y^2 + {a*b}*y - 1")
        self.nf = pari.nfinit(self.pol)
        self.index = int(pari.sqrtint(pari.poldisc(self.pol)//pari.nfdisc(self.pol)))
        self.rho = pari.Mod(pari('y'), self.pol)
        self.e = [3, a+b, (a+b)**2-2*a*b]   # traces of 1, rho, rho^2
        T = [[int(pari.trace(self.rho**(i+j))) for j in range(3)] for i in range(3)]
        self.T = T
        Ti = pari.matrix(3,3,[x for r in T for x in r])**-1
        self.dual = [sum(Ti[i,j]*self.rho**i for i in range(3)) for j in range(3)]
        self.roots = [pari.real(r) for r in pari.polroots(self.pol)]
    def elt(self, c):
        return sum(int(c[i])*self.rho**i for i in range(3)) if not isinstance(c, cypari2.gen.Gen) else c
    def coords(self, x):
        L = pari.lift(x)
        return [pari.polcoef(L, i, 'y') for i in range(3)]
    def icoords(self, x):
        return tuple(int(c) for c in self.coords(x))
    def tp(self, x):
        cp = pari.charpoly(x)
        return all((-1)**(3-i)*cp[i] > 0 for i in range(3))
    def emb(self, x):
        L = pari.lift(x)
        return [float(pari.subst(L, 'y', r)) for r in self.roots]
    def tr(self, x):
        return pari.trace(x)
    def functional(self, delta):
        """integer vector c with Tr(delta * rho^i) = c_i"""
        return [pari.trace(delta*self.rho**i) for i in range(3)]
    def issq(self, x):
        L = pari.lift(x)
        r = pari.nfroots(self.nf, pari('x^2') - L)
        return len(r) > 0

def tinkova(K):
    a, b = K.a, K.b
    out = []
    for v in range(0, b-a):
        for w in range(v*a, (v+1)*a):
            out.append(-v + (b*w+1)*K.rho - w*K.rho**2)
    return out

def square_classes(K, elts):
    """partition indices of elts into K^x/K^x2 classes"""
    groups = {}
    for i, x in enumerate(elts):
        n = int(pari.norm(x)); s = tuple(1 if z > 0 else -1 for z in K.emb(x))
        groups.setdefault((s, int(pari.core(n))), []).append(i)
    cls = {}
    reps = []
    for g in groups.values():
        local = []
        for i in g:
            for (j, c) in local:
                if K.issq(elts[i]*elts[j]):
                    cls[i] = c; break
            else:
                c = len(reps); reps.append(i); local.append((i, c)); cls[i] = c
    return cls, reps

import numpy as np
import r7_cubic as R7

class Targets:
    """elements I u (u in {1, rho}) with square classes and min-trace functionals"""
    def __init__(self, K):
        self.K = K
        I = tinkova(K)
        self.elts = I + [K.rho*x for x in I]
        self.cls, self.reps = square_classes(K, self.elts)
        self.kappa = len(self.reps)
        import pickle
        fn = __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), f'mt_{K.a}_{K.b}.pkl')
        if os.path.exists(fn):
            self.mt = pickle.load(open(fn, 'rb'))
        else:
            O = R7.Order(K.pol, [pari('1'), pari('y'), pari('y^2')])
            self.mt = []
            for x in self.elts:
                m, d = O.min_trace(x, t0=K.a+1)
                c = tuple(int(z) for z in K.functional(d))
                self.mt.append((m, c))
            pickle.dump(self.mt, open(fn, 'wb'))
        self.index = {K.icoords(x): i for i, x in enumerate(self.elts)}
        self.byfun = {}
        for i, (m, c) in enumerate(self.mt):
            self.byfun.setdefault(c, []).append(i)

def mul_table(K):
    """coords of rho^i * rho^j, i,j<5 reduction: return function mult of coordinate vectors (ints)"""
    pass

class Lattice:
    """O-lattice in K^2 with K-Gram G (2x2 of polmods), Z-basis rows: list of 6 pairs (x,y) of polmods."""
    def __init__(self, K, G, zbasis):
        self.K, self.G, self.zb = K, G, zbasis
        n = len(zbasis)
        B = [[None]*n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                u, v = zbasis[i], zbasis[j]
                val = u[0]*G[0][0]*v[0] + u[0]*G[0][1]*v[1] + u[1]*G[1][0]*v[0] + u[1]*G[1][1]*v[1]
                B[i][j] = B[j][i] = val
        self.B = B
        co = [[K.coords(B[i][j]) for j in range(n)] for i in range(n)]
        self.classical = all(pari.denominator(c) == 1 for r in co for x in r for c in x)
        self.Bc = np.array([[[int(c) if pari.denominator(c)==1 else 0 for c in co[i][j]] for j in range(n)] for i in range(n)], dtype=object)
    def Tgram(self, c):
        n = len(self.zb)
        return [[sum(c[k]*int(self.Bc[i][j][k]) for k in range(3)) for j in range(n)] for i in range(n)]
    def represented(self, tg):
        """set of target indices represented"""
        assert self.classical
        K = self.K; n = len(self.zb)
        Bc = np.array(self.Bc.tolist(), dtype=np.int64) if True else None
        out = set()
        for c, idxs in tg.byfun.items():
            m = max(tg.mt[i][0] for i in idxs)
            Tg = self.Tgram(c)
            Gp = pari.matrix(n, n, [x for r in Tg for x in r])
            V = pari.qfminim(Gp, m)[2]
            if len(V) == 0: continue
            Vn = np.array([[int(V[i, k]) for i in range(n)] for k in range(len(V))], dtype=object)
            # Q coords
            want = {K.icoords(tg.elts[i]): i for i in idxs}
            for v in Vn:
                q = tuple(int(v @ Bc[:, :, k].astype(object) @ v) for k in range(3))
                if q in want: out.add(want[q])
        return out
    def sbox(self, tg):
        r = self.represented(tg)
        return len({tg.cls[i] for i in r}), r

def free_lattice(K, G):
    zb = []
    for j in range(2):
        for i in range(3):
            v = [pari.Mod(0, K.pol), pari.Mod(0, K.pol)]; v[j] = K.rho**i
            zb.append(v)
    return Lattice(K, G, zb)

def gammas(K, al, be):
    """all gamma in O (up to sign) with al*be - gamma^2 >> 0"""
    pari.set_real_precision(60)
    rts = [pari.real(r) for r in pari.polroots(K.pol)]
    A = [pari.subst(pari.lift(al), 'y', r) for r in rts]
    Bv = [pari.subst(pari.lift(be), 'y', r) for r in rts]
    W = pari.matrix(3, 3, [sum(rts[k]**(i+j)/(A[k]*Bv[k]) for k in range(3)) for i in range(3) for j in range(3)])
    V = pari.qfminim(W, 3 + pari('1e-30'), flag=2)[2]
    out = [pari.Mod(0, K.pol)] if K.tp(al*be) else []
    for k in range(len(V)):
        g = sum(int(V[i, k])*K.rho**i for i in range(3))
        if K.tp(al*be - g*g): out.append(g)
    return out

def vec_coords(K, v):
    return [F(int(pari.numerator(c)), int(pari.denominator(c))) for z in v for c in K.coords(z)]

def from_coords(K, c):
    return [sum(pari(c[3*j+i].numerator)/c[3*j+i].denominator * K.rho**i for i in range(3)) for j in range(2)]

def zspan_hnf(K, vecs):
    """Z-basis (HNF) of span of vectors given as rational coord lists (len 6)"""
    den = lcm(*[x.denominator for v in vecs for x in v])
    Mx = pari.matrix(6, len(vecs), [int(vecs[j][i]*den) for i in range(6) for j in range(len(vecs))])
    H = pari.mathnf(Mx)
    return [[F(int(H[i, j]), den) for i in range(6)] for j in range(H.ncols())]

def lattice_from_cbasis(K, G, cb):
    return Lattice(K, G, [from_coords(K, c) for c in cb])

def o_span(K, M_cb, x):
    vs = list(M_cb)
    xe = from_coords(K, x)
    for i in range(3):
        vs.append(vec_coords(K, [K.rho**i * xe[0], K.rho**i * xe[1]]))
    return zspan_hnf(K, vs)

def glue_candidates(K, L, cb, pmax_enum=200000):
    """x in (1/p)M with B(x,M) in O, Q(x) in O, x notin M; for p | det-norm. returns list of coord vectors"""
    n = 6
    Bc = L.Bc
    det = L.B  # unused
    # volume: det of T-gram with c = functional of trace gives |N(vol)|*disc ... use Z-gram of trace form
    Tg = L.Tgram([3, K.e[1], K.e[2]])
    dz = abs(int(pari.matdet(pari.matrix(n, n, [x for r in Tg for x in r]))))
    out = []
    ps = [int(p) for p in pari.factor(dz)[0]] if dz > 1 else []
    for p in ps:
        rows = []
        for j in range(n):
            for k in range(3):
                rows.append([int(Bc[i][j][k]) % p for i in range(n)])
        A = pari.matrix(len(rows), n, [x for r in rows for x in r])
        Ker = pari.matker(A * pari.Mod(1, p))
        d = Ker.ncols()
        if d == 0: continue
        basis = [[int(pari.lift(Ker[i, j])) for i in range(n)] for j in range(d)]
        nproj = sum(p**k for k in range(d))
        if nproj > pmax_enum:
            out.append(('skip', p, d)); continue
        def proj(d):
            for lead in range(d):
                for rest in itertools.product(range(p), repeat=d-1-lead):
                    yield (0,)*lead + (1,) + rest
        for coef in proj(d):
            c = [sum(coef[t]*basis[t][i] for t in range(d)) % p for i in range(n)]
            ok = all(sum(c[i]*c[j]*int(Bc[i][j][k]) for i in range(n) for j in range(n)) % (p*p) == 0 for k in range(3))
            if ok:
                x = [sum(F(c[i], p)*cb[i][t] for i in range(n)) for t in range(6)]
                out.append(x)
    return out

def maximal_overlattices(K, G, cb, limit=200):
    """DFS over classical overlattices; returns list of maximal ones (as coord bases)"""
    seen = {}
    maxl = []
    stack = [cb]
    while stack and len(seen) < limit:
        cur = stack.pop()
        key = tuple(tuple(v) for v in cur)
        if key in seen: continue
        L = lattice_from_cbasis(K, G, cur)
        assert L.classical
        cands = glue_candidates(K, L, cur)
        seen[key] = 1
        real = [x for x in cands if not (isinstance(x, tuple))]
        skipped = [x for x in cands if isinstance(x, tuple)]
        if not real:
            maxl.append((cur, skipped))
        for x in real:
            stack.append(o_span(K, cur, x))
    return maxl, len(seen)
