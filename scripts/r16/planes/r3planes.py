import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""R3 certificate lattices: how many represented classes lie in one rational plane (up to unit scaling)?
v_l = a v_i + b v_j (a, b in K); v_l is in the plane Q v_i + Q eta^k v_j for some units iff a, b in Q^x O^x u {0}.
Prints the histogram of #classes per plane (max over planes through pairs) and the maximum."""
import sys, json, gzip, collections
from fractions import Fraction as F
from math import gcd
sys.path.insert(0, _R+'/src')
from rqf import QF
sys.set_int_max_str_digits(0)
fn = sys.argv[1]
d = json.load(gzip.open(fn) if fn.endswith('gz') else open(fn))
p = int(d['D'])
def qf(x): return QF(p, F(x[0]), F(x[1]))
zb = [[qf(c) for c in row] for row in d['zbasis']]
vecs = json.loads(d['vectors']) if isinstance(d['vectors'], str) else d['vectors']
V = []
for c in vecs:
    c = [int(x) for x in c]
    V.append([sum((zb[i][k]*QF(p, c[i], 0) for i in range(4)), QF(p, 0, 0)) for k in range(2)])
n = len(V)
def unitlike(c):
    if c.is_zero(): return True
    if p % 4 == 1: x, y = c.a - c.b, 2*c.b
    else: x, y = c.a, c.b
    den = x.denominator*y.denominator//gcd(x.denominator, y.denominator)
    X, Y = int(x*den), int(y*den); g = gcd(X, Y); X //= g; Y //= g
    c0 = QF(p, X + F(Y, 2), F(Y, 2)) if p % 4 == 1 else QF(p, X, Y)
    return abs(c0.norm()) == 1
best = 0; hist = collections.Counter(); wit = None
for i in range(n):
    for j in range(i+1, n):
        det = V[i][0]*V[j][1] - V[i][1]*V[j][0]
        if det.is_zero(): continue
        cnt = 2; mem = [i, j]
        for l in range(n):
            if l in (i, j): continue
            a = (V[l][0]*V[j][1] - V[l][1]*V[j][0])/det
            b = (V[i][0]*V[l][1] - V[i][1]*V[l][0])/det
            if unitlike(a) and unitlike(b): cnt += 1; mem.append(l)
        hist[cnt] += 1
        if cnt > best: best = cnt; wit = mem
print('p', p, 'classes', n, 'max classes in one plane (up to units)', best, 'members', wit)
print('hist over pairs', sorted(hist.items()))
