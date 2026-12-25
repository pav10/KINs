import sys, time; sys.path.insert(0,'.')
from aud import *
n=int(sys.argv[1]); ks=range(int(sys.argv[2]),int(sys.argv[3])+1)
cf=poly(n,1,1,2,-1); R=isolate(cf); F=lucas(1,20)
for k in sorted(ks,key=abs):
    t0=time.time(); x0,y0=F[2*k-1],F[2*k]
    cand=below(n,R,x0,y0); gen=[b for b in cand if exact_tp_check(cf,n,*b,x0,y0)]
    print(k,'cand',len(cand),'indec' if not gen else 'DEC',round(time.time()-t0,1),flush=True)
