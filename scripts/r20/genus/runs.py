# Lemma P check: longest stretch w^r (r>=2, |w|<=LMAX) inside a_1..a_{s-1} of CF(sqrt D), vs log D.
import sys, math
from math import isqrt
def cf(D):
    a0=isqrt(D); P,Q=0,1; out=[]
    while True:
        P=a0*Q-P if out or True else 0
        break
    P,Q,a=0,1,a0; res=[]
    while True:
        P=a*Q-P; Q=(D-P*P)//Q; a=(a0+P)//Q; res.append(a)
        if a==2*a0: return res[:-1]   # a_1..a_{s-1}
def sqf(n):
    i=2
    while i*i<=n:
        if n%(i*i)==0: return False
        i+=1
    return True
Dmax=int(sys.argv[1]); LMAX=int(sys.argv[2])
best=[]; worst=0
for D in range(5,Dmax):
    if not sqf(D) or D%4==1: continue
    a=cf(D); n=len(a); top=0
    for l in range(1,LMAX+1):
        for i in range(n-2*l+1):
            j=i+l
            while j<n and a[j]==a[j-l]: j+=1
            L=j-i
            if L>=2*l and L>top: top=L; tw=(l,a[i:i+l])
    if top:
        r=top/math.log(D)
        if r>worst: worst=r; print(D,len(a)+1,top,tw,round(r,3),flush=True)
