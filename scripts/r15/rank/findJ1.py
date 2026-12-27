"""J = 1 (unimodular) run fields for (U, a, r): t = t_U, D squarefree, primitive period (U,a^{2r+1},U,t)."""
import sys, json
from tern import *
from lib import tvals, yfield
from flist import cf_period
import cypari2; pari = cypari2.Pari(); pari.allocatemem(10**9)
def runP(U, a, r): return [U] + [a] * (2 * r + 1) + [U]
a = int(sys.argv[1]); r1, r2 = int(sys.argv[2]), int(sys.argv[3]); KU = int(sys.argv[4])
for r in range(r1, r2 + 1):
    for U in range(a + 1, a + 1 + KU):
        P = runP(U, a, r); h, g, h2, t0 = tvals(P)
        num = h - 2 * U + a; den = U * U - a * U - 1
        if num % den: continue
        t = num // den
        if t < 3 or t % h != t0 % h: continue
        D, y, n0 = yfield(P, t)
        if t % 2 == 0 and D % 4 == 1: continue
        if not pari.issquarefree(D): continue
        if cf_period(D)[:-1] != P: continue
        print(json.dumps(dict(a=a, r=r, s=2 * r + 4, U=U, t=t, D=D)), flush=True)
