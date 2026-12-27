import sys
from sq6 import *
lo,hi,SPER,umin=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
for D in range(lo,hi):
    if D%4 in (0,1): continue
    a0=isqrt(D); c0=D-a0*a0
    if c0==0 or (2*a0)//c0<umin: continue
    C=cfper(D,SPER)
    if C is None or len(C)-1!=SPER: continue
    if min(C[1::2][:-1] if False else [C[2*i+1] for i in range(SPER//2)])<umin: continue
    if not sqf(D): continue
    out,eps=scan(D,C)
    mid=out[1:-1]
    if any(o[1] or o[2] for o in mid):
        print(D,C,[(o[0],o[1],o[2]) for o in out],flush=True)
