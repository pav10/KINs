import os
import sys
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from r3_tools import *
from math import isqrt
sv=Sieve(200000)
def r2(n):  # r_{x^2+2y^2}(n)
    r=2
    for q,e in sv.factor(n).items():
        if q==2: continue
        r*= (e+1) if q%8 in (1,3) else (1-e%2)
    return r
cnt=0;bad=[]
for p in range(11,50000,8):
    if not all(p%d for d in range(2,isqrt(p)+1)): continue
    R=sum(r2((p-u*u)//2) for u in range(-isqrt(p),isqrt(p)+1) if u%2)
    cnt+=1
    if R!=2*h_neg(8*p): bad.append(p)
print("p=3 mod 8 primes <5e4:",cnt,"failures",bad[:10])
