import sys
from math import isqrt
from sympy import factorint, symbols, Poly, expand
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def Fpoly(P,a,c):
    h,g,_,h2=matP(P)
    t0=(-h2*pow(g,-1,h))%h
    # t=t0+k h, n0=(t g+h2)/h
    n00=(t0*g+h2)//h
    # x = n00 + k g - c^2 ; z = t0 + k h - a
    X0=n00-c*c; X1=g; Z0=t0-a; Z1=h
    A=X1*X1+a*X1*Z1-c*c*Z1*Z1
    B=2*X0*X1+a*(X0*Z1+X1*Z0)-2*c*c*Z0*Z1
    C=X0*X0+a*X0*Z0-c*c*Z0*Z0
    return A,B,C,h,g,t0
a,b,c=map(int,sys.argv[1:4]); V=int(sys.argv[4])
for r in range(0,6):
    L=[b]+[a,b]*r
    for W in ([],[V,V]):
        P=L[::-1]+[V]+W+[V]+L
        A,B,C,h,g,t0=Fpoly(P,a,c)
        print(r,W,'lc',A,'disc',B*B-4*A*C,'t0',t0,'h',h)
