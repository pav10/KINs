import os
import sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from r3_tools import *
from math import isqrt
def rho(n, sv):
    # number of ideals of Z[sqrt-2] of norm n  = sum_{m|n} chi_{-8}(m)
    r=1
    for q,e in sv.factor(n).items():
        if q==2: continue
        c = 1 if q%8 in (1,3) else -1
        r *= (e+1) if c==1 else (1 if e%2==0 else 0)
    return r
def rho_k2(n, p, sv):
    # ideals of norm n in Q(sqrt(-2p)) (disc -8p)
    r=1
    for q,e in sv.factor(n).items():
        if q==2 or q==p: r*= 1 if e==1 else 0; continue   # ramified: e<=1 for primitive... general: 1 if e any? ramified prime: exactly one ideal of norm q^e
        leg = pow((-2*p)%q,(q-1)//2,q)
        c = 1 if leg==1 else -1
        r *= (e+1) if c==1 else (1 if e%2==0 else 0)
    return r
bad=0; tot=0
for p in range(23, 6000, 4):
    if not all(p%d for d in range(2,isqrt(p)+1)): continue
    sv=Sieve(4*p); disc=-8*p; cache={}
    for (j,t,N) in indec_data(p):
        fac=sv.factor(N)
        if not rep_x2_2y2(fac): continue
        cl = norm_classes(N,fac,disc,cache)
        nid = 1
        for q,e in fac.items():
            if disc%q==0: continue
            leg = 1 if pow(disc%q,(q-1)//2,q)==1 else -1
            nid *= (e+1) if leg==1 else 1
        tot+=1
        if N<=p/2 and len(cl)!=nid: bad+=1; print("collision small",p,N,len(cl),nid)
        if N>p/2 and len(cl)!=nid: print("  (large N collision)",p,N,len(cl),nid)
print("checked",tot,"bad",bad)
