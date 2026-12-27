"""Search unimodular interior-pair lattices: run (U, a, a), c=1, a=2m, i=m-1, i'=m+1."""
from diag import *
from lattice import exact_sq_classes
from flist import cf_period
import sys, json, time
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
R1,R2,M,KU,out = int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]
for r in range(R1,R2+1):
  for m in range(2,M+1):
    a=2*m
    for U in range(a+1,a+1+KU):
        P=runP(U,a,a,r); h,g,h2,t0=tvals(P)
        t=t0
        if t<3: continue
        if (U*U-a*U-1)*t+2*U-a!=h: continue
        D,y,n0=yfield(P,t)
        if t%2==0 and D%4==1: continue
        from sympy import factorint
        if D.bit_length()>230: continue
        if not sqfree(D): continue
        if cf_period(D)[:-1]!=P: continue
        d=run_data(P,t,1); Gt,Fm=interior_lattice(d['G'],a,m-1,m+1,m)
        t1=time.time()
        cl,pe=exact_sq_classes(D,Gt,basisK(D))
        rec=dict(r=r,s=2*r+4,m=m,U=U,t=t,D=D,classes=len(cl),hit=sum(1 for x in pe if x),per_edge=pe,detN=int((Gt[0][0]*Gt[1][1]-Gt[0][1]*Gt[0][1]).norm()),sec=round(time.time()-t1,1))
        open(out,'a').write(json.dumps(rec)+'\n')
        print({k:v for k,v in rec.items() if k!='per_edge'},flush=True)
