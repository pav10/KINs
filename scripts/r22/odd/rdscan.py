# RD-type shapes: A = f^2 + k with k | 4f  (f nearest integer to sqrt A), t-flanked run shapes, W in {(), (w,w)}
import sys, json
from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,X):
    L=[b]+[a,b]*r; return L[::-1]+list(X)+L
a,b,c,r=map(int,sys.argv[1:5]); Vmax=int(sys.argv[5]); wmax=int(sys.argv[6])
Ws=[()] if wmax==0 else [(w,w) for w in range(1,wmax+1)]
for W in Ws:
  for V in range(a+1,Vmax+1):
    X=(V,)+W+(V,)
    P=shape(a,b,c,r,X); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g
    f=isqrt(A); 
    if (f+1)**2-A < A-f*f: f+=1
    k=A-f*f
    if k==0: continue
    if (4*f)%k==0:
        print(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=list(W),k=k,f=f,l=l,P=P)),flush=True)
