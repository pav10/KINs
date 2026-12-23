"""All s=2 fields from (u,k): Delta = k(u^2 k + 4) fundamental, k>=2. Verify s=2 by CF. Output D list up to Dmax."""
import sys; sys.path.insert(0,'.')
from fields import sqf
from rqf import cf_quadratic
Dmax=int(sys.argv[1]); out=set()
for u in range(1,100000):
    if 4*u*u>Dmax*4+100 and u>3: pass
    k=2
    while True:
        Delta=k*(u*u*k+4)
        if Delta%4==0: D=Delta//4
        else: D=Delta
        if Delta>4*Dmax: break
        ok = (Delta%4==1 and sqf(D)) or (Delta%4==0 and D%4 in (2,3) and sqf(D))
        if ok and D<=Dmax:
            P,Q=(1,2) if D%4==1 else (0,1)
            per=cf_quadratic(P,Q,D)[1]
            if len(per)==2 and per[0]==u: out.add(D)
        k+=1
    if u*u*2*2>4*Dmax: break
for D in sorted(out): print(D)
