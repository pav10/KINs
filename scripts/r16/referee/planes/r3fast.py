import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Independent audit: ALL vectors with indecomposable values (one per O^x-orbit) in an R3 certificate lattice,
square classes, and the coplanarity test over all orbit representatives (not only stored class reps).
Plane test: z in Q(u x) + Q(u' y) for units u,u'  <=>  coefficients a, b of z in basis (x, y) lie in Q^x O^x."""
import sys, json, gzip, time
from fractions import Fraction as F
from math import gcd, isqrt
sys.path.insert(0, _R+'/src')
from rqf import QF, cf_quadratic, fundamental_unit, same_square_class
import cypari2; pari = cypari2.Pari(); pari.allocatemem(2*10**9)
sys.set_int_max_str_digits(0)
import mpmath; mpmath.mp.dps = 60
def mf(x): return mpmath.mpf(x.numerator)/x.denominator

fn = sys.argv[1]
d = json.load(gzip.open(fn) if fn.endswith('gz') else open(fn))
D = int(d['D']); assert D % 4 == 3
def q(c): return QF(D, F(c[0]), F(c[1]))
G = [[q(c) for c in r] for r in d['gram']]
zb = [[q(c) for c in r] for r in d['zbasis']]
def B(x, y): return x[0]*G[0][0]*y[0] + x[0]*G[0][1]*y[1] + x[1]*G[1][0]*y[0] + x[1]*G[1][1]*y[1]
Bz = [[B(zb[i], zb[j]) for j in range(4)] for i in range(4)]
for r in Bz:
    for z in r: assert z.is_integral(), 'not classical'
eps, _n = fundamental_unit(D); assert _n == 1
e2 = eps*eps
pre, per = cf_quadratic(0, 1, D)
cf = list(pre) + per*4
# convergents of sqrt D
alph = [QF(D, 1, 0)]
pm1, qm1, p0, q0 = 1, 0, cf[0], 1
alph.append(QF(D, p0, q0))
k = 1
while True:
    p, qq = cf[k]*p0 + pm1, cf[k]*q0 + qm1
    pm1, qm1, p0, q0 = p0, q0, p, qq
    alph.append(QF(D, p, qq)); k += 1
    if alph[-1] == e2: break
    if k > len(cf) - 2: raise RuntimeError('eps^2 not reached')
kend = len(alph) - 1; assert kend % 2 == 0
edges = list(range(0, kend, 2))
t0 = time.time()
vecs = {}   # key tuple -> value
for i in edges:
    al, mu = alph[i], alph[i+1]
    # delta: Tr(delta al) = 1, Tr(delta mu) = 0 ; delta = x + y sqrtD: Tr(delta z) = 2(x z.a + y z.b D)
    a11, a12, a21, a22 = 2*al.a, 2*al.b*D, 2*mu.a, 2*mu.b*D
    det = a11*a22 - a12*a21
    x = a22/det; y = -a21/det
    dl = QF(D, x, y)
    assert dl.is_tot_pos()
    T = [[(dl*Bz[r][c]).trace() for c in range(4)] for r in range(4)]
    assert all(t.denominator == 1 for row in T for t in row)
    Tm = pari.matrix(4, 4, [int(t) for row in T for t in row])
    U = pari.qflllgram(Tm)
    Tr_ = U.mattranspose()*Tm*U
    res = pari.qfminim(Tr_, 1, None, 2)
    W = res[2]
    for c in range(int(pari.matsize(W)[1])):
        yv = W[c]
        xv = U*yv
        xv = [int(xv[j]) for j in range(4)]
        if next(z for z in xv if z != 0) < 0: xv = [-z for z in xv]
        vecs[tuple(xv)] = i
print('D', D, 's', d.get('s'), 'edges in eps^2-domain', len(edges), 'vectors', len(vecs), 'time %.1f' % (time.time()-t0), flush=True)
V = []; vals = []
for xv in vecs:
    v = [sum((zb[j][kk]*xv[j] for j in range(4)), QF(D, 0, 0)) for kk in range(2)]
    V.append(v); vals.append(B(v, v))
# square classes mod K^x^2
cls = []; reps = []
for v in vals:
    for ci, r in enumerate(reps):
        if same_square_class(v, r): cls.append(ci); break
    else:
        reps.append(v); cls.append(len(reps)-1)
print('square classes', len(reps), '(certificate lower bound', d.get('s_sq_lower_bound'), ')', flush=True)
# check stored reps are among our vectors' classes
n = len(V)
def unitlike(c):
    if c.is_zero(): return True
    X, Y = c.a, c.b
    den = X.denominator*Y.denominator//gcd(X.denominator, Y.denominator)
    Xi, Yi = int(X*den), int(Y*den); g = gcd(Xi, Yi)
    return abs(QF(D, Xi//g, Yi//g).norm()) == 1
import pickle
pickle.dump(dict(keys=list(vecs), cls=cls), open('vecs_%d.pkl' % D, 'wb'))
DET = {}
for i in range(n):
    for j in range(i+1, n):
        DET[i, j] = V[i][0]*V[j][1] - V[i][1]*V[j][0]; DET[j, i] = -DET[i, j]
sqD = mpmath.sqrt(D)
def lr(c):   # log|s1 c| - log|s2 c|, robust
    a, b = mf(c.a), mf(c.b); N = mf(c.norm())
    if (c.a >= 0) == (c.b >= 0): s1 = abs(a + b*sqD); s2 = abs(N)/s1
    else: s2 = abs(a - b*sqD); s1 = abs(N)/s2
    return mpmath.log(s1) - mpmath.log(s2)
LR = {k: (None if v.is_zero() else lr(v)) for k, v in DET.items()}
le2 = 2*mpmath.log(mf(eps.a) + mf(eps.b)*sqD)
def isint(t): return abs(t/le2 - mpmath.nint(t/le2)) < mpmath.mpf(10)**-20
best = 2; hits = []; cand = 0
for i in range(n):
    for j in range(i+1, n):
        if cls[i] == cls[j]: continue
        dt = DET[i, j]; mem = [i, j]; l0 = LR[i, j]
        if l0 is None: continue
        for l in range(n):
            if cls[l] in (cls[i], cls[j]): continue
            if LR[l, j] is None or LR[i, l] is None: continue
            if not isint(LR[l, j] - l0) or not isint(LR[i, l] - l0): continue
            cand += 1
            a = DET[l, j]/dt; b = DET[i, l]/dt
            if unitlike(a) and unitlike(b): mem.append(l)
        ncl = len(set(cls[m] for m in mem))
        if ncl > best: best = ncl; hits = [(i, j, mem)]
print('vectors', n, 'float candidates', cand, 'max #classes in one plane (all orbit reps, unit rescaling):', best, hits[:3], 'time %.1f' % (time.time()-t0), flush=True)
