# brute Pell-hit search for t-flanked INTERIOR shapes; keep hits with gcd(x,z) a perfect square (necessary for ideal-square det)
from math import isqrt, gcd
import sys, json
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
r=int(sys.argv[1]); K=int(sys.argv[2]); k0=int(sys.argv[3]); w=int(sys.argv[4]); out=open(sys.argv[5],'a')
shapes=[(4,4,1),(6,6,1),(8,8,1),(9,9,1),(10,10,1),(8,2,2),(12,3,2),(16,4,2),(18,2,3),(27,3,3),(16,1,4),(36,1,6),(32,2,4)]
Ws=[[]]+[[x,x] for x in range(1,16)]
jobs=[(sh,V,W) for sh in shapes for V in range(sh[0]+1,sh[0]+21) for W in Ws]
for idx,((a,b,c),V,W) in enumerate(jobs):
    if idx%w!=k0: continue
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    h,g,_,h2=matP(P); t0=(-h2*pow(g,-1,h))%h
    for k in range(K):
        t=t0+k*h
        if t%2==0 or t<=max(P): continue
        n0=(t*g+h2)//h; x=n0-c*c; z=t-a
        F=x*x+a*x*z-c*c*z*z
        if F>0:
            j=isqrt(F)
            if j*j==F:
                gg=gcd(x,z); 
                out.write(json.dumps(dict(a=a,b=b,c=c,r=r,V=V,W=W,P=P,k=k,t=t,j=j,g=gg,gsq=isqrt(gg)**2==gg))+'\n'); out.flush()
