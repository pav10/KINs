"""first few members t = t0 + k h of the run family (U, a^{2r+1}, U, t) with D squarefree and primitive period."""
import sys, json
from tern import *
from lib import tvals, yfield
from flist import cf_period
from sympy import factorint
a, r, U, cnt = map(int, sys.argv[1:5])
P = [U] + [a] * (2 * r + 1) + [U]; h, g, h2, t0 = tvals(P)
k = 0; found = 0
while found < cnt:
    t = t0 + k * h; k += 1
    if t < U + 1: continue
    D, y, n0 = yfield(P, t)
    if t % 2 == 0 and D % 4 == 1: continue
    if any(e > 1 for e in factorint(D).values()): continue
    if cf_period(D)[:-1] != P: continue
    print(json.dumps(dict(a=a, r=r, U=U, t=t, D=D, s=2 * r + 4))); found += 1
