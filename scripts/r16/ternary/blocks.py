import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Evaluate the block bound of Theorem R16.4: s_sq(M) <= (r-1)s + 2c(r)(1 + floor(log q / log L)) for odd r
(c(3) = 10), where q = K(u_1..u_{s-1}) (interior continuant of the CF period of omega), u_max = max edge length
(odd-index partial quotient), L = sqrt(Delta)/((u_max+1)(u_max+2)).  usage: python3 blocks.py D [D ...]"""
import sys, math
sys.path.insert(0, _R+"/scripts/r15/rank")
from fieldrun import cf_period
for D in map(int, sys.argv[1:]):
    cf = cf_period(D); s = len(cf)
    K0, K1 = 1, cf[0]
    for a in cf[1:-1]: K0, K1 = K1, a * K1 + K0
    Delta = D if D % 4 == 1 else 4 * D
    umax = max(cf[i] for i in range(0, s - 1, 2))
    L = math.sqrt(Delta) / ((umax + 1) * (umax + 2))
    N = 1 + math.floor(math.log(K1) / math.log(L)) if L > 1 else None
    print(dict(D=D, s=s, q=K1, umax=umax, L=round(L, 1), blocks=N, bound3=(2 * s + 20 * N) if N else None,
               trivial3=3 * s))
