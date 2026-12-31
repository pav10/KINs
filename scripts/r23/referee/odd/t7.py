# c=4 RD family (16,1,4), X=(17,17): (1) 4A=F^2-5 and 5F^2-9=w^2 for r<=60; (2) [Q_P] = [f_8]*[(d1,0,-A/d1)], d1=(w+4)/50, at RD r
from base import *
import sys
a,b,c=16,1,4
bad=0
for r in range(0,61):
    d=data(a,b,c,r,(17,17)); A=d['A']; F=isqrt(4*A+5); 
    ok=F*F==4*A+5; w=isqrt(5*F*F-9); ok2=w*w==5*F*F-9
    if not(ok and ok2): bad+=1; print('fail',r)
print('identities r<=60 failures:',bad)
for r in eval(sys.argv[1]):
    d=data(a,b,c,r,(17,17)); A,h,g=d['A'],d['h'],d['g']; F=isqrt(4*A+5); w=isqrt(5*F*F-9)
    w = w if (w+4)%50==0 else -w
    assert (w+4)%50==0 and 5*((w+4)//50)*((w-4)//2)==A
    d1=abs((w+4)//50)
    Qq=Q((h,-2*g,h*c*c-a*g)); fD=Q(formD(d,a,c))
    out=[]
    for n in (8,-8,40,-40):
        N=abs(n)
        for B in range(0,2*N,2):
            if (B*B-4*A)%(4*N): continue
            Cc=(B*B-4*A)//(4*n)
            if gcd(n,B,Cc)!=1: continue
            f=Q((n,B,Cc))
            if not equiv(f*f,fD): continue
            out.append((n,B,[s for s in (1,-1) if equiv(Qq,f*Q((s*d1,0,-s*A//d1)))]))
    print('r',r,'F%5',F%5,'d1',d1 if d1<10**12 else 'big','  (n,B,signs s with Q_P ~ f_n*(s d1,0,.)):',out,flush=True)
