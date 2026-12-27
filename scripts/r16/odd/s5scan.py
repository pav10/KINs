import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# targeted: fields with period (P,t), P=(p1,p2,p2,p1) [s=5] or (p1,p2,p3,p3,p2,p1) [s=7]; exact S_uni (all unimodular lattices).
# outcome: S_uni = 2s+2 at s=5/7 would CERTIFY attainment of the odd bound beyond s = 3.
import sys,time,json
sys.path.insert(0,_R+'/scripts/r12/s34'); sys.path.insert(0,_R+'/src')
from unimod import *
from indec import cf_list
from sympy import factorint
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
mode,k0,w,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
f=open(out,'a'); cnt=0
shapes=[]
R=range(3,19)
if mode=='5':
    shapes=[(p1,p2) for p1 in R for p2 in R]
else:
    shapes=[(p1,p2,p3) for p1 in range(3,10) for p2 in range(3,10) for p3 in range(3,10)]
for idx,sh in enumerate(shapes):
    if idx%w!=k0: continue
    P=list(sh)+list(sh)[::-1]
    h,g,_,h2=matP(P); t0=(-h2*pow(g,-1,h))%h
    got=0
    for kk in range(0,30):
        t=t0+kk*h
        if t<=max(P): continue
        n0=(t*g+h2)//h
        D = t*t+4*n0 if t%2 else t*t//4+n0
        if any(e>1 for e in factorint(D).values()): continue
        cf,dl,s=cf_list(D,2)
        if s!=len(P)+1: continue
        try:
            r=run(D)
        except AssertionError:
            continue
        got+=1
        r.pop('pats'); r['P']=P; r['t']=t
        f.write(json.dumps(r)+'\n'); f.flush()
        if got>=2: break
