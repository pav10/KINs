from math import isqrt
import sys
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
a,b,c,r,VM=map(int,sys.argv[1:6])
for V in range(a+1,VM):
  for w in range(1,VM):
    W=[w,w]
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    h,g,_,h2=matP(P)
    t0=(-h2*pow(g,-1,h))%h
    for k in range(0,3):
        t=t0+k*h
        n0=(t*g+h2)//h
        x=n0-c*c; z=t-a
        F=x*x+a*x*z-c*c*z*z
        if F>0 and isqrt(F)**2==F: print(V,w,k,t%2,t,isqrt(F),flush=True)
