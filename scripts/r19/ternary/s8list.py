import sys
from sq6 import cfper
from srch1h import sqf
lo,hi=int(sys.argv[1]),int(sys.argv[2])
for D in range(lo,hi):
    if D%4 in (0,1): continue
    C=cfper(D,8)
    if C is None or len(C)-1!=8 or not sqf(D): continue
    u1,u2,u3,u4=C[1:5]
    W=u2+u4+u2*u3*u4
    if (u2**3+u4**3)%W==0: print(D,C,"W",W,flush=True)
