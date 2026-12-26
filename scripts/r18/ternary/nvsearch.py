import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Search fields with even period s and an edge E0 (alpha=1) such that x_u = 1 + u mu0 lies in {1,eps} K^{x2}
for some u = |v|^2, v with pairwise distinct nonzero squares (rank-one twist N_v has a unimodular overlattice).
Usage: python3 nvsearch.py Dmin Dmax s"""
import sys
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import *
from run3 import edges_raw
from rqf import fundamental_unit
from indec import cf_list
from math import isqrt
def sqfree(n):
    p = 2
    while p*p <= n:
        if n % (p*p) == 0: return False
        p += 1
    return True
TRI = {}
for a in range(1, 12):
    for b in range(a+1, 12):
        for c in range(b+1, 12):
            TRI.setdefault(a*a+b*b+c*c, (a, b, c))
lo, hi, S = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
for D in range(lo, hi):
    if isqrt(D)**2 == D or not sqfree(D): continue
    _, _, s = cf_list(D, 2)
    if s != S: continue
    s, E = edges_raw(D)
    eps, Ne = fundamental_unit(D)
    for k, (al, mu, u1) in enumerate(E[:s//2]):
        if al != QF(D, 1, 0) and k > 0:
            pass
        for u, v in sorted(TRI.items()):
            if u > u1: break
            x = al + mu*u          # general vertex alpha: det = alpha^2 (alpha + u mu)
            n = x.norm()
            if n.denominator != 1 or isqrt(int(n))**2 != n: continue
            for j in (0, 1):
                y = x * (eps if j else QF(D, 1, 0)) * (al if True else 1)  # det = al^2 x ~ x; for al != 1 need al*x? no: al^2 square
                y = x * (eps if j else QF(D, 1, 0))
                if y.is_square_in_K():
                    print("CAND D", D, "s", s, "edge", k, "u_E", u1, "u", u, "v", v, "N(x_u)", n, "eps^%d" % j, flush=True)
