import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# Adversarial search: split rational planes L = Z g + Z f+ with Gram [[th, a0 c],[a0 c, n c]] (c = c+),
# i.e. f+ axis, f- = n g - a0 f+ the other axis (Q(f-) = n(n th - a0^2 c), B(f+,f-) = 0).  Count all
# x in L with Q(x) indecomposable (finite box), their square classes, compare with Theorem S.
import sys, math, itertools
sys.path.insert(0, _R+'/src')
from fractions import Fraction as F
from rqf import QF, tp_unit, same_square_class
from indec import indecomposables, normalize_unit
PHI = (1+5**.5)/2
def sqf(n): return all(n % (p*p) for p in range(2, math.isqrt(n)+1))
class K:
    def __init__(s, D):
        s.D = D; s.Delta = D if D % 4 == 1 else 4*D
        s.om = QF(D, F(1,2), F(1,2)) if D % 4 == 1 else QF(D, 0, 1)
        s.eta = tp_unit(D)
        s.ind = set((c.a, c.b) for c in indecomposables(D))
    def isind(s, b):
        if not b.is_tot_pos(): return False
        c = normalize_unit(b, s.eta); return (c.a, c.b) in s.ind
    def small(s, T):
        out = []
        for x in range(-T, T+1):
            for y in range(-T, T+1):
                c = QF(s.D, x, 0) + s.om*y
                if c.is_tot_pos() and c.trace() <= T: out.append(c)
        return out
def values(k, G):
    D = k.D
    e = [ (float(G[i][j].a) + float(G[i][j].b)*math.sqrt(D)) for i in range(2) for j in range(2)]
    e2 = [ (float(G[i][j].a) - float(G[i][j].b)*math.sqrt(D)) for i in range(2) for j in range(2)]
    def mineig(m):
        a, b, d = m[0], m[1], m[3]; tr = a+d; det = a*d-b*b
        return (tr - math.sqrt(max(tr*tr-4*det, 0)))/2
    m1, m2 = mineig(e), mineig(e2)
    if m1 <= 0 or m2 <= 0: return None
    R = math.sqrt(math.sqrt(k.Delta/4/(m1*m2))) + 1e-9
    vs = []
    for x1 in range(0, int(R)+1):
        for x2 in range(-int(R), int(R)+1):
            if x1 == 0 and x2 <= 0: continue
            if x1*x1+x2*x2 > R*R: continue
            q = G[0][0]*x1*x1 + G[0][1]*(2*x1*x2) + G[1][1]*x2*x2
            if k.isind(q): vs.append(((x1, x2), q))
    return vs
def nclasses(vs):
    reps = []
    for _, q in vs:
        if not any(same_square_class(q, r) for r in reps): reps.append(q)
    return len(reps)
if __name__ == '__main__':
    lo, hi, nmax, T = map(int, sys.argv[1:5])
    hist = {}; best = []
    for D in range(lo, hi+1):
        if math.isqrt(D)**2 == D or not sqf(D): continue
        k = K(D); sm = k.small(T)
        for n in range(2, nmax+1):
            for a0 in range(1, n//2+1):
                if math.gcd(a0, n) != 1: continue
                for c in sm:
                    for th in sm:
                        fm = th*n - c*(a0*a0)
                        if not fm.is_tot_pos(): continue
                        G = [[th, c*a0], [c*a0, c*n]]
                        vs = values(k, G)
                        if not vs: continue
                        nc = nclasses(vs)
                        hist[(len(vs),nc)] = hist.get((len(vs),nc), 0) + 1
                        if nc >= 2 or len(vs) >= 2:
                            # Theorem S bound: DD = (n*det F0 stuff) computed below
                            best.append((D, n, a0, str(c), str(th), len(vs), nc, [v for v, _ in vs]))
                            print('>=3', best[-1], flush=True)
    print('hist #classes', hist)
