import os
import sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from r3_tools import *
from math import isqrt, sqrt
def rho(n, sv):
    r=1
    for q,e in sv.factor(n).items():
        if q==2: continue
        r *= (e+1) if q%8 in (1,3) else (1-e%2)
    return r
def tern(p,q,sv):
    # r_{u^2+q x^2+2q y^2}(p) = sum_u 2 rho((p-u^2)/q)
    s=0
    for u in range(-isqrt(p),isqrt(p)+1):
        m=p-u*u
        if m>0 and m%q==0: s+=2*rho(m//q,sv)
    return s
ps=[p for p in range(100,20000) if p%4==3 and all(p%d for d in range(2,isqrt(p)+1))]
import random; random.seed(1)
for p in random.sample(ps,12):
    sv=Sieve(4*p); a,P,Q=cf_sqrt(p); s=len(a)-1; h=h8(p)
    runs={}
    for j in range(0,s,2):
        q=Q[j+1]; tot=0
        for t in range(a[j+1]):
            n=Q[j]+2*t*P[j+1]-t*t*q; tot+=rho(n,sv)
        runs.setdefault(q,[]).append(tot)
    small=sorted(runs)[:4]
    print(p, p%8, "h8=",h, " ".join(f"q={q}:runs{runs[q]} tern/2={tern(p,q,sv)//2}" for q in small))
