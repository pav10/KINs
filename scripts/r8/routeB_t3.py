import os
import sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from r3_tools import *
from math import isqrt
import cypari2; P=cypari2.Pari()
def rho_sf(n,sv):
    r=1
    for q,e in sv.factor(n).items():
        if e>1: return 0
        if q==2: continue
        r*= 2 if q%8 in (1,3) else 0
    return r
def runs_lb(p,sv,ymax=None):
    a,Pp,Q=cf_sqrt(p); s=len(a)-1; tot=0; byQ={}
    for j in range(0,s,2):
        q=Q[j+1]
        if ymax and q>ymax: continue
        r=sum(rho_sf(Q[j]+2*t*Pp[j+1]-t*t*q,sv) for t in range(a[j+1]))
        tot+=r; byQ[q]=byQ.get(q,0)+r
    return tot,byQ
for p in [811, 4111, 17659, 98179, 294319, 636931, 814531]:
    sv=Sieve(4*p); h=h8(p); hK=int(P(f"quadclassunit({4*p})[1]"))
    nu=nu_distribution(p,sv=sv); avg=2*sum(nu.values())/h
    tot,byQ=runs_lb(p,sv)
    tot30,_=runs_lb(p,sv,30)
    print(p,p%8,"hK",hK,"h8",h,"nu*",max(nu.values()),"avg %.2f"%avg,"LB_all %.2f"%(4*tot/h),"LB_Q<=30 %.2f"%(4*tot30/h),
          {q:round(4*v/h,2) for q,v in sorted(byQ.items())[:6]})
