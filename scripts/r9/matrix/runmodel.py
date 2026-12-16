import sys, time, json
from model import *
from math import isqrt
def sqf(n): return all(n%(p*p) for p in range(2,isqrt(n)+1))
def valid(m):
    if m%2: return sqf(m*m+4)
    n=m//2; return n%2==1 and sqf(n*n+1)
def fac(n):
    f=[];p=2
    while p*p<=n:
        while n%p==0: f.append(p); n//=p
        p+=1
    if n>1: f.append(n)
    return f
lo,hi=int(sys.argv[1]),int(sys.argv[2])
for m in range(lo,hi+1):
    if not valid(m): continue
    t=time.time()
    U=unimodular_diags(m); K3=k3_diags(m)
    bu=max((nclasses(x,m),x) for x in U); b3=max(((nclasses(x[1],m),x) for x in K3), default=(0,None))
    D = m*m+4 if m%2 else (m*m+4)//4
    rec=dict(m=m,D=D,fac=fac(D),unimod=bu[0],unimod_w=bu[1],k3=b3[0],k3_w=b3[1],S=max(bu[0],b3[0],2 if D>5 else 1),sec=round(time.time()-t,1))
    print(json.dumps(rec),flush=True)
