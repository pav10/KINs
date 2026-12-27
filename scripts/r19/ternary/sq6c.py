import sys
from sq6 import *
from srch1h import T3
lo,hi,SPER=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
best=0
for D in range(lo,hi):
    if D%4 in (0,1): continue
    C=cfper(D,SPER)
    if C is None or len(C)-1!=SPER: continue
    if not sqf(D): continue
    out,eps=scan(D,C)
    ds=[]
    for (u,Sl,Rl) in out:
        ds.append(sorted(set(abs(j-jj) for j,_ in Sl for jj,_ in Rl)-{0}))
    # E0 and E1 (and E2 by symmetry), need common divisor q
    from math import gcd
    g=0; qq=None
    for d0 in ds[0]:
        for d1 in ds[1]:
            if gcd(d0,d1)>g: g=gcd(d0,d1)
    if g>=int(sys.argv[4]):
        print(D,C,ds,"g",g,flush=True)
