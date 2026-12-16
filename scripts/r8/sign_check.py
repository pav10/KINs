# Checks (CERTIFIED-type) for Prop G.1 (sign rule) and Prop G.3 (ramified odd primes never principal under (H)).
import sys; sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..')); sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', '..', 'src'))
from r3_tools import cf_sqrt, has_H
from math import isqrt
def isprime(n): return n>1 and all(n%d for d in range(2,isqrt(n)+1))
def sqfree(n): return all(n%(d*d) for d in range(2,isqrt(n)+1))
bad1=bad2=nprime=ncomp=0
for D in range(7,30000,4):
    if not sqfree(D): continue
    a,P,Q=cf_sqrt(D); s=len(a)-1
    if isprime(D):
        nprime+=1
        for k in range(1,s+1):
            q=Q[k]
            if q>2 and isprime(q) and q*q<D:
                if (k%2==1) != (q%4==3): bad1+=1; print("sign rule fails",D,k,q)
    elif has_H(D):
        ncomp+=1
        for k in range(1,s):
            q=Q[k]
            g=1
            # odd divisor d of D, 1<d<D, appearing as Q_k means a_d principal
            if q%2==1 and 1<q<D and D%q==0: bad2+=1; print("ramified principal",D,k,q)
print("primes",nprime,"sign-rule failures",bad1,"| composite (H) fields",ncomp,"odd-ramified-principal",bad2)
