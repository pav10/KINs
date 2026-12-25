from lib import *
from lattice import exact_sq_classes
from flist import cf_period
import sys, time
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
U,a,r,i,ip,m,nk = map(int, sys.argv[1:8])
b=a; P=runP(U,a,b,r); h,g,h2,t0=tvals(P)
cnt=0
for k in range(0,200):
    t=t0+k*h
    if t<3: continue
    D,y,n0=yfield(P,t)
    if t%2==0 and D%4==1: continue
    if not sqfree(D): continue
    if cf_period(D)[:-1]!=P: print('period mismatch',D); continue
    d=run_data(P,t,1)
    Gt,Fm=interior_lattice(d['G'],b,i,ip,m)
    dt=Gt[0][0]*Gt[1][1]-Gt[0][1]*Gt[0][1]
    assert dt.is_tot_pos() and Gt[0][0].is_tot_pos()
    integral = all(x.is_integral() for row in Gt for x in row)
    t1=time.time()
    cl,pe=exact_sq_classes(D,Gt,basisK(D))
    cl0,pe0=exact_sq_classes(D,d['G'],basisK(D))
    print(dict(r=r,s=2*r+4,k=k,t=t,D=D,Ndet=dt.norm(),Ndet_run=d['det'].norm(),integral=integral,classes=len(cl),per_edge=pe,run_classes=len(cl0),sec=round(time.time()-t1,1)),flush=True)
    cnt+=1
    if cnt>=nk: break
