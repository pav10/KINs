"""Independent auditor code (no repo / R3 / TQ imports).  K = Q(sqrt D), elements (a, b) = a + b sqrt D, Fractions.
Sail from the CF of the reduced generator theta; edges mod (O^x)^2; T_E = alpha-coordinate in basis (alpha_E, mu_E);
norm-1 vectors via PARI qfminim on the integral Gram (after LLL); square classes by explicit square roots."""
from fractions import Fraction as F
from math import isqrt, lcm
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)

class K:
    D = None
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = o if isinstance(o, K) else K(o); return K(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, K) else K(o); return K(s.a - o.a, s.b - o.b)
    def __neg__(s): return K(-s.a, -s.b)
    def __mul__(s, o):
        o = o if isinstance(o, K) else K(o)
        return K(s.a * o.a + K.D * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def conj(s): return K(s.a, -s.b)
    def norm(s): return s.a * s.a - K.D * s.b * s.b
    def tr(s): return 2 * s.a
    def __eq__(s, o): o = o if isinstance(o, K) else K(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def sign(s, emb):  # exact sign of a + emb*b*sqrt D
        a, b = s.a, emb * s.b
        if b == 0: return (a > 0) - (a < 0)
        if a >= 0 and b >= 0: return 1
        if a <= 0 and b <= 0: return -1
        c = a * a - K.D * b * b
        return (1 if a > 0 else -1) * ((c > 0) - (c < 0))
    def totpos(s): return s.sign(1) > 0 and s.sign(-1) > 0
    def __repr__(s): return f"({s.a}+{s.b}r)"

def setup(D):
    K.D = D
    r = isqrt(D)
    if D % 4 == 1:
        fo = (1 + r) // 2                     # floor(omega)
        P, Q = 2 * fo - 1, 2
    else:
        P, Q = r, 1
    th = K(F(P, Q), F(1, Q))
    # CF of (P + sqrt D)/Q, reduced => purely periodic
    cf = []; P0, Q0 = P, Q; p, q = P, Q
    while True:
        c = (p + r) // q; cf.append(c)
        p = c * q - p; q = (D - p * p) // q
        if (p, q) == (P0, Q0): break
    return th, cf

def incoords(x, th):     # x = c0 + c1 theta
    c1 = x.b / th.b; c0 = x.a - c1 * th.a
    return c0, c1

def isint(x, th):
    c0, c1 = incoords(x, th); return c0.denominator == 1 and c1.denominator == 1

def sail(D):
    th, cf = setup(D); s = len(cf)
    c = lambda i: cf[i % s]
    beta = {-1: K(1), 0: th}
    for i in range(1, 2 * s + 2): beta[i] = c(i) * beta[i - 1] + beta[i - 2]
    eps = beta[s - 1]
    edges = [(beta[2 * j - 1], beta[2 * j], c(2 * j + 1)) for j in range(s)]
    return th, cf, eps, edges

def alpha_coord(x, al, mu):
    # solve x = A al + B mu over Q (coordinates in 1, sqrt D)
    det = al.a * mu.b - al.b * mu.a
    return (x.a * mu.b - x.b * mu.a) / det

def bform(G, v, w):
    n = len(G); s = K(0)
    for i in range(n):
        if v[i] == 0: continue
        for j in range(n):
            if w[j] == 0: continue
            s = s + v[i] * G[i][j] * w[j]
    return s

def zbasis(gens, th, r):
    """Z-basis of the Z-span of gens (vectors in K^r)."""
    rows = []
    for v in gens:
        row = []
        for x in v: row += list(incoords(x, th))
        rows.append(row)
    L = 1
    for row in rows:
        for x in row: L = lcm(L, x.denominator)
    M = pari.matrix(len(rows), 2 * r, [int(x * L) for row in rows for x in row])
    H = pari.mathnf(M.mattranspose())       # columns: basis of the column span
    basis = []
    for j in range(2 * r):
        col = [F(int(H[i, j]), L) for i in range(2 * r)]
        basis.append(tuple(K(col[2 * k]) + K(col[2 * k + 1]) * th for k in range(r)))
    return basis

def free_gens(th, r):
    e = lambda k, x: tuple(x if j == k else K(0) for j in range(r))
    return [e(k, K(1)) for k in range(r)] + [e(k, th) for k in range(r)]

def enumerate_values(G, basis, edges, th):
    n = len(basis); r = len(G)
    Bm = [[bform(G, basis[i], basis[j]) for j in range(n)] for i in range(n)]
    for row in Bm:
        for x in row: assert isint(x, th), "not classical"
    per = []
    for (al, mu, u) in edges:
        T = [[alpha_coord(Bm[i][j], al, mu) for j in range(n)] for i in range(n)]
        assert all(t.denominator == 1 for row in T for t in row)
        Tg = pari.matrix(n, n, [int(t) for row in T for t in row])
        Ul = pari.qflllgram(Tg)
        Tr = Ul.mattranspose() * Tg * Ul
        res = pari.qfminim(Tr, 1, flag=2)
        vecs = res[2]
        vals = []
        for k in range(int(pari.matsize(vecs)[1])):
            cvec = Ul * vecs[:, k] if False else None
            col = [int(vecs[i, k]) for i in range(n)]
            z = [sum(int(Ul[i, j]) * col[j] for j in range(n)) for i in range(n)]
            v = [K(0)] * r
            for i in range(n):
                if z[i]:
                    v = [v[t] + basis[i][t] * z[i] for t in range(r)]
            val = bform(G, v, v)
            A = alpha_coord(val, al, mu); B = (val - A * al)
            assert A == 1 and val.totpos()
            bq = (val - al); bb = bq.b / mu.b if mu.b != 0 else None
            assert bq == bb * mu and 0 <= bb <= u and bb.denominator == 1
            if val not in vals: vals.append(val)
        per.append(vals)
    return per

def is_rat_square(q):
    q = F(q)
    if q < 0: return None
    n, d = q.numerator, q.denominator
    a, b = isqrt(n), isqrt(d)
    return F(a, b) if a * a == n and b * b == d else None

def is_square(z):
    N = z.norm(); n = is_rat_square(N)
    if n is None: return False
    for sgn in (1, -1):
        u2 = (z.a + sgn * n) / 2; u = is_rat_square(u2)
        if u is None: continue
        if u == 0:
            v2 = z.a / K.D if z.b == 0 else None
            if v2 is not None:
                v = is_rat_square(v2)
                if v is not None and K(0, v) * K(0, v) == z: return True
            continue
        v = z.b / (2 * u)
        if K(u, v) * K(u, v) == z: return True
    return False

def classes(vals):
    cl = []
    for x in vals:
        if not any(is_square(x * c) for c in cl): cl.append(x)
    return cl

def leading_minors_totpos(G):
    import itertools
    def det(M):
        if len(M) == 1: return M[0][0]
        s = K(0)
        for j in range(len(M)):
            minor = [row[:j] + row[j + 1:] for row in M[1:]]
            t = M[0][j] * det(minor)
            s = s + t if j % 2 == 0 else s - t
        return s
    return all(det([row[:k] for row in G[:k]]).totpos() for k in range(1, len(G) + 1)), det(G)

def trace_det(G, basis):
    n = len(basis)
    T = pari.matrix(n, n, [int(bform(G, basis[i], basis[j]).tr()) for i in range(n) for j in range(n)])
    return int(pari.matdet(T))
