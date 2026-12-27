import sys; sys.path.insert(0,'.')
from fractions import Fraction as F
from qd import Q
from cert import continuants
import itertools
for (r,V,W) in [(1,10,[]),(2,10,[]),(2,11,[]),(3,10,[]),(1,10,[10,10]),(2,10,[11,11])]:
    P=[9]*(2*r+1)+[V]+W+[V]+[9]*(2*r+1); n=len(P); cc=n//2; j0=cc-r
    h,g,_,h2=continuants(P); t0=(-h2*pow(g,-1,h))%h
    # D(k) coefficients: h^2 D(t) = (ht+2g)^2+4 , t=t0+kh
    A2=h*h; A1=2*t0*h+4*g; A0=((h*t0+2*g)**2+4)//(h*h)
    assert ((h*t0+2*g)**2+4)%(h*h)==0
    disc=A1*A1-4*A2*A0
    norms={}
    for k in (3,4,5):
        t=t0+k*h; n0=(t*g+h2)//h; Dp=t*t+4*n0
        y=Q(Dp,F(t,2),F(1,2)); seq=[t]+(P+[t])*3; beta=[Q(Dp,1),y]
        for i in range(1,3*n): beta.append(beta[-1]*seq[i]+beta[-2])
        B=lambda i: beta[i+1]
        vals=[]
        for j in range(j0-1,cc+1):
            al,mu=B(2*j-1),B(2*j); u=(V if j==j0-1 else 9)
            pos=[V-9+1,V-1] if j==j0-1 else [1,8]
            for q in pos: vals.append(((j,q),(al+mu*q).norm()))
        for key,nv in vals: norms.setdefault(key,[]).append(nv)
    lin=all(v[0]-2*v[1]+v[2]==0 for v in norms.values())
    forms={key:(v[1]-v[0], v[0]-3*(v[1]-v[0])) for key,v in norms.items()}  # slope, value at k=0
    roots=[F(-b0,s) for (s,b0) in forms.values()]
    print(f"r={r} V={V} W={W} s={n+1}: D(k) disc={disc}; {len(forms)} values; linear={lin}; slopes>0={all(s>0 for s,_ in forms.values())}; distinct roots={len(set(roots))==len(roots)}")
