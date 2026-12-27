# brute search: t-flanked interior-frame shapes with N(det G_S) a square (necessary for a unimodular overlattice)
from math import isqrt
import sys, itertools
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
r=int(sys.argv[1]); K=int(sys.argv[2]); k0=int(sys.argv[3]); w=int(sys.argv[4])
shapes=[(4,4,1),(8,2,2),(16,1,4),(6,6,1),(12,3,2),(18,2,3),(36,1,6),(8,8,1),(16,4,2),(32,2,4),(9,9,1),(27,3,3)]
Ws=[[]]+[[x,x] for x in range(1,25)]+[[x,y,y,x] for x in range(1,8) for y in range(1,8)]
jobs=[(sh,V,W) for sh in shapes for V in range(sh[0]+1,sh[0]+25) for W in Ws]
for idx,((a,b,c),V,W) in enumerate(jobs):
    if idx%w!=k0: continue
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    h,g,_,h2=matP(P)
    t0=(-h2*pow(g,-1,h))%h
    for k in range(0,K):
        t=t0+k*h
        if t<=max(P) or t%2==0: continue
        n0=(t*g+h2)//h
        x=n0-c*c; z=t-a
        F=x*x+a*x*z-c*c*z*z
        if F>0 and isqrt(F)**2==F: print((a,b,c),r,V,W,k,t,isqrt(F),flush=True)
