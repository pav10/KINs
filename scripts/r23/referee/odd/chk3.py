import sys; sys.argv=['x','1']
from base import data, pari
from indep_propA import compose, equiv, red
from math import gcd, isqrt
def inv(f): return (f[0],-f[1],f[2])
def gen_chars(f,A):
    # full genus characters for disc 4A (incl. dyadic via Cox table with n=-A); evaluate on value coprime to 2A
    a,b,c=f
    for x in range(0,80):
        for y in range(-80,80):
            if gcd(x,y)!=1: continue
            m=a*x*x+b*x*y+c*y*y
            if m and gcd(m,2*A)==1: break
        else: continue
        break
    ps=[int(p) for p in pari.factor(A)[0] if p!=2]
    v=[int(pari.kronecker(m,p)) for p in ps]
    d=(-1)**((m-1)//2) if m%2 else 0; e_=(-1)**((m*m-1)//8)
    n=(-A)%8
    if n%4==1: v.append(d)
    elif n==6: v.append(e_)
    elif n==2: v.append(d*e_)
    elif n==4: v.append(d)
    elif n==0: v+= [d,e_]
    return tuple(v)
for shp in [(16,1,4,1,(17,17)),(9,9,1,1,(20,20))]:
    a,b,c,r,X=shp; d=data(*shp); A,h,g,l,e=d['A'],d['h'],d['g'],d['l'],d['e']; D=4*A
    q=(h,-2*g,h*c*c-a*g)
    if a%2==0: E=e//4; b0=g+(a//2)*h
    else: E=e; b0=(g+a*h*pow(2,-1,e))%e
    fD=(E,2*b0,(b0*b0-A)//E)
    print(shp,'A=',A,'A mod 8',A%8,'fac',pari.factor(A),'prim',gcd(gcd(*q[:2]),q[2]))
    gq=gen_chars(q,A); GS=[];R=[]
    for n0 in pari.divisors(abs(e*l)):
        for n in (int(n0),-int(n0)):
            N=abs(n)
            for B in (range(0,2*N,2) if N>1 else [0]):
                if (B*B-D)%(4*N): continue
                f=(n,B,(B*B-D)//(4*n))
                if gcd(gcd(*f[:2]),f[2])!=1: continue
                G=gen_chars(f,A)==gq; S=equiv(compose(f,f),fD,D)
                if G and S:
                    GS.append((n,B)); 
                    if equiv(f,q,D): R.append((n,B))
    print(' (G)+(S):',len(GS),GS[:20]); print(' and ~Q_P:',len(R),R)
