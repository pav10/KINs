from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
import sys
r=int(sys.argv[1]); a=int(sys.argv[2]); b=a; c=1
for V in range(a+1,a+40):
    L=[b]+[a,b]*r; P=L[::-1]+[V,V]+L
    h,g,_,h2=matP(P)
    t0=(-h2*pow(g,-1,h))%h
    sols=[]
    for k in range(0,200000):
        t=t0+k*h; n0=(t*g+h2)//h
        x=n0-c*c; z=t-a
        F=x*x+a*x*z-c*c*z*z
        if F>0 and isqrt(F)**2==F: sols.append((k,t%2,isqrt(F)))
    print(V,h,sols[:6],flush=True)
