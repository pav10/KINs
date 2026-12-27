"""Search: K = Q(sqrt D), D = 2,3 mod 4 squarefree, s even >= 6.  E0 = {1 + t mu0}, mu0 = a0 + sqrt D, 0<=t<=u1.
Find t (sum of 3 distinct positive squares) with x_t in {1, eps} K^x2.  Prints D, s, cf, t, which unit, N(pi)."""
import sys
from math import isqrt
def sqf(n):
    p=2
    while p*p<=n:
        if n%(p*p)==0: return False
        p+=1 if p==2 else 2
    return True
def cf(D):
    a0=isqrt(D); m,d,a=0,1,a0; out=[a0]
    while True:
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; out.append(a)
        if a==2*a0: return out
def issq(n):
    if n<0: return None
    r=isqrt(n); return r if r*r==n else None
def sqK(x,y,D):
    # is x + y sqrt D a square of an element of Q(sqrt D) (integral: p,q ints)?
    N=x*x-y*y*D; n=issq(N)
    if n is None: return None
    for nn in (n,-n):
        if (x+nn)%2: continue
        p=issq((x+nn)//2)
        if p is None: continue
        q2=(x-nn)
        if q2%(2*D): continue
        q=issq(q2//(2*D))
        if q is None: continue
        for qq in (q,-q):
            if 2*p*qq==y: return (p,qq)
    return None
T3=set()
for a in range(1,40):
  for b in range(a+1,40):
    for c in range(b+1,40): T3.add(a*a+b*b+c*c)
lo,hi=int(sys.argv[1]),int(sys.argv[2])
for D in range(lo,hi):
    if D%4 in (0,1) or not sqf(D): continue
    a0=isqrt(D)
    if 2*a0 < 15: continue
    c0=D-a0*a0
    u1=(2*a0)//c0  # first partial quotient of sqrt D after a0 is floor((sqrt D+a0)/c0)
    if u1<15: continue
    C=cf(D); s=len(C)-1
    if s%2 or s<6: continue
    # eps = p_{s-1} + q_{s-1} sqrt D
    p0,q0,p1,q1=1,0,C[0],1
    for i in range(1,s):
        p0,q0,p1,q1=p1,q1,C[i]*p1+p0,C[i]*q1+q0
    ep,eq=p1,q1
    assert ep*ep-eq*eq*D==1
    for t in range(14,u1):
        if t not in T3: continue
        x,y=1+t*a0,t
        N=x*x-y*y*D
        if issq(N) is None: continue
        r=sqK(x,y,D)
        if r: print("D",D,"s",s,"cf",C,"t",t,"x_t=pi^2 pi",r,"N(pi)",r[0]**2-r[1]**2*D,flush=True); continue
        # x/eps = x*conj(eps)
        X,Yv=x*ep-y*eq*D, y*ep-x*eq
        r=sqK(X,Yv,D)
        if r: print("D",D,"s",s,"cf",C,"t",t,"x_t=eps pi^2 pi",r,"N(pi)",r[0]**2-r[1]**2*D,flush=True)
