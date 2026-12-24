"""Theorem B instances: for odd a with a^2-4 = l^2+4g^2 and odd k in {(a-l)/2,(a+l)/2}, k>=5: targets x_{m,h+-g}, x_{m-2,h+-g+2}, m=a-(k-3)/2, h=(a+3)/2.
Exact integer check of 2 x e_j = beta^2 + rho beta''^2 (j=k+2) and prime witnesses that the 8 elements {x_i, rho x_i} are pairwise distinct in K^x/K^x2."""
import sys
from math import isqrt
from itertools import combinations
def run(a):
    b=2*a+3
    def mul(x,y):
        c=[0]*5
        for s in range(3):
            for t in range(3): c[s+t]+=x[s]*y[t]
        for d in (4,3):
            k=c[d]; c[d]=0; c[d-1]+=k*(a+b); c[d-2]-=k*a*b; c[d-3]+=k
        return c[:3]
    add=lambda x,y:[x[s]+y[s] for s in range(3)]; sc=lambda k,x:[k*t for t in x]
    one=[1,0,0]; rho=[0,1,0]; phi=[a,-1,0]; theta=mul(rho,[-a,1,0])
    X=lambda m,n: add(one,add(sc(m,phi),sc(n,theta)))
    res=[]
    for g in range(1,a,2):
        l2=a*a-4-4*g*g
        if l2<=0: break
        l=isqrt(l2)
        if l*l!=l2: continue
        k=[t for t in ((a-l)//2,(a+l)//2) if t%2][0]
        if k<5: continue
        m=a-(k-3)//2; h=(a+3)//2; j=k+2
        ok=True
        for s in (1,-1):
            n=h+s*g; x=X(m,n); e=X(0,j); beta=X(0,j+s*g); b2=sc(2*m-1,phi)
            ok&= sc(2,mul(x,e))==add(mul(beta,beta),mul(rho,mul(b2,b2)))
        tg=[(m,h+g),(m,h-g),(m-2,h+g+2),(m-2,h-g+2)]
        ok&=all(1<=mm<=a-1 and 1<=nn<=a+3 for mm,nn in tg)
        els=[X(*t) for t in tg]+[mul(rho,X(*t)) for t in tg]
        def wit(pr):
            p=3
            while p<20000:
                p+=2
                if any(p%q==0 for q in range(3,isqrt(p)+1,2)): continue
                for r in range(p):
                    if (r*(r-a)*(r-b)-1)%p==0:
                        v=sum(pr[s]*pow(r,s,p) for s in range(3))%p
                        if v and pow(v,(p-1)//2,p)==p-1: return p
            return None
        dist=all(wit(mul(u,w)) for u,w in combinations(els,2))
        res.append(dict(a=a,k=k,g=g,targets=tg,identity_and_range=ok,eight_distinct_classes=dist))
    return res
for a in map(int,sys.argv[1:]):
    for r in run(a): print(r,flush=True)
