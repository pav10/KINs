import os as _os
import sys, random
sys.path.insert(0,_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "."))
from aud_common import *
from math import gcd
random.seed(15)
def normform(P):
    h,g,h2,t0=family(P); n=len(P)
    def N_at(k, x_fn):
        t=t0+k*h; n0=(t*g+h2)//h; D=t*t+4*n0
        y,beta=sail(P,t,D)
        return nrm(x_fn(beta),D), y, beta, D
    pts=[]
    half=(n-1)//2
    for j in range(half+1):
        u=P[2*j]
        for q in range(u+1):
            if (j,q)==(0,0) or (j,q)==(half,u): continue
            if q==u: continue   # = (j+1,0)
            pts.append((j,q))
    return h,g,h2,t0,pts
bad=0; npts=0; npal=0
for trial in range(400):
    L=random.choice([1,2,3,4,5])
    half=[random.randint(1,7) for _ in range(L)]; mid=[random.randint(1,7)]
    P=half+mid+half[::-1]
    n=len(P); h,g,h2,t0,pts=normform(P)
    if h%2==0: pass
    npal+=1
    def x_of(j,q): return lambda b: add(b[2*j-1], sc(q,b[2*j]))
    forms={}
    for (j,q) in pts:
        vals=[]
        for k in (0,1):
            t=t0+k*h; n0=(t*g+h2)//h; D=t*t+4*n0
            y,beta=sail(P,t,D)
            x=x_of(j,q)(beta)
            assert x[1]!=0
            # A(x) = coefficient of -y' ; x = p - A y', y'=t-y => x = (p - A t) + A y ; y=(t+sqrtD)/2 => b-coeff=A/2
            A=2*x[1]
            vals.append(nrm(x,D))
        a=vals[1]-vals[0]; b=vals[0]
        forms[(j,q)]=(a,b,A)
    halfidx=(n-1)//2
    for (j,q),(a,b,A) in forms.items():
        npts+=1
        jb,qb=halfidx-j,P[2*j]-q
        if qb==P[2*jb]: jb,qb=jb+1,0
        Ab=forms[(jb,qb)][2]
        ok = a==A*Ab and 1<=A<h and 1<=Ab<h and abs(b)<=2*h*h and gcd(int(a),int(b))==1
        if not ok: bad+=1; print("A2 fail",P,(j,q),a,b,A,Ab,h)
    # L1, L2 forms (only meaningful with t odd, but as polynomials in k): h^2 D = (ht+2g-2)(ht+2g+2)
    h1=gcd(h,g-1); h2p=gcd(h,g+1)
    L1=(h*h, h*t0+2*g-2) ; L2=(h*h, h*t0+2*g+2)
    if h%2: assert (h*t0+2*g-2)%(h1*h1)==0 or True
    keys=list(forms)
    for i,x in enumerate(keys):
        a1,b1,_=forms[x]; xb=(halfidx-x[0],P[2*x[0]]-x[1])
        if xb[1]==P[2*xb[0]]: xb=(xb[0]+1,0)
        for z in keys[i+1:]:
            if z==xb: 
                if forms[z][:2]!=forms[x][:2]: bad+=1; print("mirror forms differ")
                continue
            a2,b2,_=forms[z]
            if a1*b2-a2*b1==0: bad+=1; print("proportional",P,x,z)
        zs=[a1*d-c*b1==0 for (c,d) in (L1,L2)]
        if sum(zs)!=(1 if x==xb else 0): bad+=1; print("L-prop",P,x,zs)
print(f"palindromes {npal}, sail points {npts}, failures {bad}")
