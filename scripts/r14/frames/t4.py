from diag import *
import sys
from flist import cf_period
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
U,a,r,i,ip,m = map(int, sys.argv[1:7]); b=a
P=runP(U,a,b,r); h,g,h2,t0=tvals(P)
for k in range(0,int(sys.argv[7])):
    t=t0+k*h; D,y,n0=yfield(P,t)
    if (t%2==0 and D%4==1) or not sqfree(D) or cf_period(D)[:-1]!=P: print('skip',k,D); continue
    d=run_data(P,t,1); Gt,Fm=interior_lattice(d['G'],b,i,ip,m)
    res=values(D,Gt); lab,reps=label(res)
    print('k',k,'D',D,'s',len(res),'classes',len(reps),lab)
    eps=d['eps']; 
    # norms of the values
    for E,vals in enumerate(res):
        print('  E',E,[ (v.norm()) for v in vals])
