# find shapes X (even palindromes) with 4A_r - (nearest square) constant in r  (A_r = f_r^2 + k structure)
import sys, itertools
from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def A_of(a,b,c,r,X):
    L=[b]+[a,b]*r; P=L[::-1]+list(X)+L
    h,g,_,h2=matP(P); return g*g+a*g*h-c*c*h*h, h2-c*c*h+a*g
def kval(N):
    s=isqrt(N); 
    k1=N-s*s; k2=N-(s+1)**2
    return k1 if abs(k1)<=abs(k2) else k2
a,b,c=map(int,sys.argv[1:4]); Vmax=int(sys.argv[4]); wmax=int(sys.argv[5])
Xs=[(V,V) for V in range(a+1,Vmax+1)]+[(V,w,w,V) for V in range(a+1,Vmax+1) for w in range(1,wmax+1)]
Xs+=[(V,w1,w2,w2,w1,V) for V in range(a+1,min(Vmax,a+12)+1) for w1 in range(1,wmax+1) for w2 in range(1,wmax+1)]
for X in Xs:
    ks=[kval(4*A_of(a,b,c,r,X)[0]) for r in (4,5,6,7)]
    if len(set(ks))==1 or (ks[0]==ks[2] and ks[1]==ks[3] and abs(ks[0])<10**6):
        A2,l=A_of(a,b,c,2,X)
        print(X,'k(4A_r)=',ks,'l=',l,'A_2=',A2,flush=True)
