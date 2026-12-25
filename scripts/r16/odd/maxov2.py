import sys, json
import ovodd
from ovodd import *
ovodd.STRICT=False
P=eval(sys.argv[1]); a,b,c,i,r=map(int,sys.argv[2:7]); K=int(sys.argv[7])
h,g,_,h2=matP(P); t0=(-h2*pow(g,-1,h))%h
for k in range(K):
    t=t0+k*h
    if t%2==0 or t<=max(P): continue
    D,G,d,X,j0=build(P,t,a,b,c,i,r)
    if not sqfree(D): continue
    ov,msg=ovodd.overlattice(D,G,d)
    if ov is None: print(k,msg); continue
    cl0,pe0=exact_sq_classes(D,G,basisK(D))
    cl,pe=exact_sq_classes(D,G,ov['basis'])
    print(k,'index',ov['index'],'classical',ov['classical'],'M_S classes',len(cl0),pe0,'M_max classes',len(cl),pe,flush=True)
