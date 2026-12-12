import os
import sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from r3_tools import *
from math import isqrt
import cypari2; Pa=cypari2.Pari()
bad=0; n=0
for p in range(103,60000,4):
    if not all(p%d for d in range(2,isqrt(p)+1)): continue
    if int(Pa(f"quadclassunit({4*p})[1]"))!=1: continue
    a,P,Q=cf_sqrt(p); s=len(a)-1; n+=1
    got={}
    for k in range(1,s,2):
        got.setdefault(Q[k],set()).add((-P[k])%Q[k])
        assert isqrt(p)-Q[k] < P[k] <= isqrt(p)
    for q in range(3,isqrt(p)+1,4):
        f=Sieve(q+1).factor(q) if q>1 else {}
        if any(e>1 for e in f.values()) or any(pow(p%l,(l-1)//2,l)!=1 for l in f): continue
        roots={u for u in range(q) if (u*u-p)%q==0}
        if got.get(q,set())!=roots: bad+=1; print("mismatch",p,q,roots,got.get(q))
    if p%8==3: assert 2 in got and len(got[2])==1
print("h=1 primes checked",n,"mismatches",bad)
