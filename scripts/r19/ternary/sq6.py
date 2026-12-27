"""For s = SPER fields (D = 2,3 mod 4 squarefree), list squares (S) and eps-squares (R) on the window edges
E_0..E_{s/2-1} (sail from 1 to eps).  Elements as (x,y) = x + y sqrt D."""
import sys
from math import isqrt, gcd
from srch1h import sqf, issq, sqK
def mul(a,b,D): return (a[0]*b[0]+a[1]*b[1]*D, a[0]*b[1]+a[1]*b[0])
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def sc(k,a): return (k*a[0],k*a[1])
def window(D,C):
    s=len(C)-1; a0=C[0]
    beta=(1,0); mu=(a0,1); E=[]
    for i in range(s//2):
        u=C[2*i+1]; E.append((beta,mu,u))
        beta=add(beta,sc(u,mu))
        if 2*i+2<=s-1: mu=add(mu,sc(C[2*i+2],beta))
    return E,beta
def cfper(D,maxs):
    a0=isqrt(D); m,d,a=0,1,a0; C=[a0]
    while len(C)<=maxs+1:
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; C.append(a)
        if a==2*a0: return C
    return None
def scan(D,C):
    E,eps=window(D,C)
    ep=eps; out=[]
    for k,(b,m,u) in enumerate(E):
        Sl=[];Rl=[]
        for j in range(u+1):
            x=add(b,sc(j,m))
            N=x[0]**2-x[1]**2*D
            if issq(N) is None: continue
            r=sqK(x[0],x[1],D)
            if r: Sl.append((j,r)); continue
            X=(x[0]*ep[0]-x[1]*ep[1]*D, x[1]*ep[0]-x[0]*ep[1])
            r=sqK(X[0],X[1],D)
            if r: Rl.append((j,r))
        out.append((u,Sl,Rl))
    return out,eps
if __name__=="__main__":
    lo,hi,SPER=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    for D in range(lo,hi):
        if D%4 in (0,1): continue
        C=cfper(D,SPER)
        if C is None or len(C)-1!=SPER: continue
        if not sqf(D): continue
        out,eps=scan(D,C)
        assert eps[0]**2-eps[1]**2*D==1
        # interesting: some middle edge with an S or R
        mid=out[1:-1]
        if any(o[1] or o[2] for o in mid):
            print(D,C,[(o[0],[j for j,_ in o[1]],[j for j,_ in o[2]]) for o in out],flush=True)
