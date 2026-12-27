"""Unimodular interior-pair lattices: run (U,a,a), c=1, pair (i, a-i) with 1+i(a-i)=m^2.
Certify S = #classes via R1 evaluator. D squarefree via PARI."""
from diag import *
from lattice import exact_sq_classes
from flist import cf_period
import sys, json, time, cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
pairs={4:(1,3,2),6:(2,4,3),8:(3,5,4),9:(1,8,3),10:(4,6,5),12:(5,7,6),16:(1,15,4)}
R1,R2,KU,out = int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
alist=[int(x) for x in sys.argv[5].split(',')]
for r in range(R1,R2+1):
  for a in alist:
    i,ip,m=pairs[a]
    for U in range(a+1,a+1+KU):
        P=runP(U,a,a,r); h,g,h2,t0=tvals(P); t=t0
        if t<3 or (U*U-a*U-1)*t+2*U-a!=h: continue
        D,y,n0=yfield(P,t)
        if t%2==0 and D%4==1: continue
        t1=time.time()
        if not pari.issquarefree(D): continue
        if cf_period(D)[:-1]!=P: continue
        d=run_data(P,t,1); from frame import frameG; Gt=frameG(d,i,ip,m)
        assert all(x.is_integral() for row in Gt for x in row) and Gt[0][0].is_tot_pos()
        dt=Gt[0][0]*Gt[1][1]-Gt[0][1]*Gt[0][1]; assert dt.is_tot_pos() and dt==d['eps']
        cl,pe=exact_sq_classes(D,Gt,basisK(D))
        rec=dict(r=r,s=2*r+4,a=a,i=i,U=U,t=t,D=D,classes=len(cl),hit=sum(1 for x in pe if x),per_edge=pe,sec=round(time.time()-t1,1))
        open(out,'a').write(json.dumps(rec)+'\n')
        print({k:v for k,v in rec.items() if k!='per_edge'},flush=True)
