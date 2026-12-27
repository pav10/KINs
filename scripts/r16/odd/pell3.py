from math import isqrt
import sys
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
r=int(sys.argv[1]); K=int(sys.argv[2]); VM=int(sys.argv[3])
shapes=[]
for b in range(1,13):
  for c in range(1,5):
    a=b*c*c
    if a>40: continue
    shapes.append((a,b,c))
for (a,b,c) in shapes:
  for V in range(a+1,a+VM):
    for w in [None]+list(range(1,VM)):
      W=[] if w is None else [w,w]
      L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
      h,g,_,h2=matP(P)
      t0=(-h2*pow(g,-1,h))%h
      for k in range(0,K):
        t=t0+k*h; n0=(t*g+h2)//h
        if t<=max(P) or t%2==0: continue
        x=n0-c*c; z=t-a
        F=x*x+a*x*z-c*c*z*z
        if F>0 and isqrt(F)**2==F: print((a,b,c),r,V,W,k,t,isqrt(F),flush=True)
