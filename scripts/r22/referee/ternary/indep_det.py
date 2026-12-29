"""Independent referee check (no repo code): for D = 2,3 mod 4, s = 6 field, enumerate ALL case A / B / C window
configurations (Prop S pencil model) that are exactly classical tp definite at D, compute closed-window values
Q(y) (y norm-1 for P0,P1,P2) exactly, keep those with >= 7 square classes, and test for every ordered pair
det G_c * eps * det G_c' in K^x2; for det-ok pairs report |classes(c) u eps*classes(c')|.
Usage: python3 indep_det.py D"""
import sys, math, itertools
from fractions import Fraction as Fr
D = int(sys.argv[1]); assert D % 4 in (2, 3)
r = math.isqrt(D); assert r * r != D
# CF of sqrt D
m, d, a = 0, 1, r; cf = []
while True:
    m = d * a - m; d = (D - m * m) // d; a = (r + m) // d; cf.append(a)
    if a == 2 * r: break
assert len(cf) == 6, cf
u1, u2, u3 = cf[0], cf[1], cf[2]; assert cf[3] == u2 and cf[4] == u1
# arithmetic in Z[sqrt D] as tuples
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def mul(x, y): return (x[0] * y[0] + D * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def sc(k, x): return (k * x[0], k * x[1])
def sig(x): return (x[0], -x[1])
def nrm(x): return x[0] * x[0] - D * x[1] * x[1]
def tp(x): return x[0] > 0 and x[0] * x[0] > D * x[1] * x[1]
Z = (0, 0); ONE = (1, 0)
mu0 = (r, 1); b1 = add(ONE, sc(u1, mu0)); mu1 = add(mu0, sc(u2, b1)); b2 = add(b1, sc(u3, mu1))
mu2 = add(mu1, sc(u2, b2)); eps = add(b2, sc(u1, mu2))
assert nrm(eps) == 1 and tp(eps)
# check u1 is the edge length (1 + t mu0 tp for t <= u1, not u1+1)
assert tp(add(ONE, sc(u1, mu0))) and not tp(add(ONE, sc(u1 + 1, mu0)))
def isqrtQ(q):
    if q < 0: return None
    q = Fr(q); a, b = q.numerator, q.denominator
    sa, sb = math.isqrt(a), math.isqrt(b)
    return Fr(sa, sb) if sa * sa == a and sb * sb == b else None
def issq(x):
    if x == Z: return False
    N = nrm(x); n = math.isqrt(N) if N >= 0 else -1
    if N < 0 or n * n != N: return False
    for p2 in (Fr(x[0] + n, 2), Fr(x[0] - n, 2)):
        p = isqrtQ(p2)
        if p is None: continue
        if p == 0:
            q2 = Fr(x[0], D); q = isqrtQ(q2)
            if q is not None and x[1] == 0: return True
            continue
        q = Fr(x[1], 1) / (2 * p)
        if p * p + D * q * q == x[0] and 2 * p * q == x[1]: return True
    return False
def sameclass(x, y): return issq(mul(x, y))
def det3(G):
    t1 = mul(G[0][0], sub(mul(G[1][1], G[2][2]), mul(G[1][2], G[2][1])))
    t2 = mul(G[0][1], sub(mul(G[1][0], G[2][2]), mul(G[1][2], G[2][0])))
    t3 = mul(G[0][2], sub(mul(G[1][0], G[2][1]), mul(G[1][1], G[2][0])))
    return add(sub(t1, t2), t3)
def tpdef(G):
    d2 = sub(mul(G[0][0], G[1][1]), mul(G[0][1], G[1][0]))
    return tp(G[0][0]) and tp(d2) and tp(det3(G))
def ipd(M):  # integer positive definite 3x3
    a = M[0][0]; d2 = M[0][0] * M[1][1] - M[0][1] ** 2
    d3 = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] ** 2) - M[0][1] * (M[0][1] * M[2][2] - M[1][2] * M[0][2])
          + M[0][2] * (M[0][1] * M[1][2] - M[1][1] * M[0][2]))
    return a > 0 and d2 > 0 and d3 > 0, d3
def norm1(P):
    ok, dt = ipd(P); assert ok
    # |y_i| <= sqrt((P^-1)_ii) = sqrt(cof_ii/det)
    cof = [P[1][1] * P[2][2] - P[1][2] ** 2, P[0][0] * P[2][2] - P[0][2] ** 2, P[0][0] * P[1][1] - P[0][1] ** 2]
    B = [math.isqrt(c // dt) + 1 for c in cof]
    out = []
    for y in itertools.product(*[range(-b, b + 1) for b in B]):
        if sum(y[i] * P[i][j] * y[j] for i in range(3) for j in range(3)) == 1: out.append(y)
    return out
def qv(G, y):
    s = Z
    for i in range(3):
        for j in range(3):
            if y[i] and y[j]: s = add(s, sc(y[i] * y[j], G[i][j]))
    return s
def classes_of(vals):
    cl = []
    for v in vals:
        assert tp(v)
        if not any(sameclass(v, c) for c in cl): cl.append(v)
    return cl
def allmats(hi, cong):
    # all sym integer 3x3 posdef with 1<=diag<=hi, up to signed permutations (sorted diag, m12,m13>=0)
    for d1 in range(1, hi + 1):
        for d2 in range(d1, hi + 1):
            for d3 in range(d2, hi + 1):
                for m12 in range(0, math.isqrt(d1 * d2) + 1):
                    if m12 * m12 >= d1 * d2: continue
                    for m13 in range(0, math.isqrt(d1 * d3) + 1):
                        if m13 * m13 >= d1 * d3: continue
                        b = math.isqrt(d2 * d3)
                        for m23 in range(-b, b + 1):
                            M = [[d1, m12, m13], [m12, d2, m23], [m13, m23, d3]]
                            if cong(M) and ipd(M)[0]: yield M
w = 2 + u2 * u3; n = 1 + u1 * u2
congI = lambda M: all((M[i][j] - (i == j)) % u2 == 0 for i in range(3) for j in range(3))
cfgs = []; nadm = {'A': 0, 'B': 0}
for X in allmats(n, congI):
    P2 = [[w * X[i][j] - (i == j) for j in range(3)] for i in range(3)]
    if not ipd(P2)[0]: continue
    Y = [[((n if i == j else 0) - X[i][j]) // u2 for j in range(3)] for i in range(3)]
    G = [[add(ONE if i == j else Z, sc(Y[i][j], mu0)) for j in range(3)] for i in range(3)]
    if not tpdef(G): continue
    nadm['A'] += 1
    I3 = [[int(i == j) for j in range(3)] for i in range(3)]
    vals = set()
    for P in (I3, X, P2):
        for y in norm1(P): vals.add(qv(G, y))
    if len(vals) < 7: continue
    cl = classes_of(sorted(vals))
    if len(cl) < 7: continue
    split = any(all(X[i][j] == 0 for j in range(3) if j != i) for i in range(3))
    cfgs.append(('A', X, split, G, cl))
    GC = [[mul(eps, sig(G[i][j])) for j in range(3)] for i in range(3)]
    assert tpdef(GC)
    cfgs.append(('C', X, split, GC, [mul(eps, sig(v)) for v in cl]))
for M in allmats(w - 1, congI):
    A = [[(w if i == j else 0) - M[i][j] for j in range(3)] for i in range(3)]
    if not ipd(A)[0]: continue
    Y = [[(M[i][j] - (i == j)) // u2 for j in range(3)] for i in range(3)]
    G = [[add(b1 if i == j else Z, sc(Y[i][j], mu1)) for j in range(3)] for i in range(3)]
    if not tpdef(G): continue
    nadm['B'] += 1
    I3 = [[int(i == j) for j in range(3)] for i in range(3)]
    vals = set()
    for P in (I3, M, A):
        for y in norm1(P): vals.add(qv(G, y))
    if len(vals) < 7: continue
    cl = classes_of(sorted(vals))
    if len(cl) < 7: continue
    split = any(all(M[i][j] == 0 for j in range(3) if j != i) for i in range(3))
    cfgs.append(('B', M, split, G, cl))
print("D", D, "shape", (u1, u2, u3), "admissible", nadm, "#configs >= 7 classes", len(cfgs))
for c in cfgs: print(" ", c[0], c[1], "split" if c[2] else "NONSPLIT", len(c[4]))
dets = [det3(c[3]) for c in cfgs]
ok = 0
for i, c in enumerate(cfgs):
    for j, cp in enumerate(cfgs):
        if sameclass(dets[i], mul(eps, dets[j])):
            U = list(c[4])
            for v in cp[4]:
                ev = mul(eps, v)
                if not any(sameclass(ev, u) for u in U): U.append(ev)
            ok += 1
            print("DET-OK", c[0], c[1], c[2], "|", cp[0], cp[1], cp[2], "union classes", len(U))
print("det-ok ordered pairs", ok)
