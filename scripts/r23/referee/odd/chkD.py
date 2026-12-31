import sys; sys.argv=['x','1']
from base import data, pari
from indep_propA import compose, equiv
from math import isqrt, gcd
for r in (1,6,11,16,21,26):
    d=data(16,1,4,r,(17,17)); A=d['A']; F=isqrt(4*A+5); assert F*F==4*A+5
    u=pari.quadunit(4*A); T=int(pari.real(u)); U=int(pari.imag(u))
    # quadunit(4A) = T + U*w with w = sqrt(A); Degert eps = (2F^2-5)/5 + (4F/5) sqrt A
    eT=(2*F*F-5); eU=4*F
    nrm=int(pari.norm(u))
    w=isqrt(5*F*F-9); w = w if (w+4)%50==0 else -w; d1=abs((w+4)//50)
    print('r',r,'F%5',F%5,'Degert==quadunit:',(5*T==eT and 5*U==eU) or (5*T==eT and 5*U==-eU),'N(fund unit)',nrm,
          'prim amb form:',gcd(d1,A//d1)==1,'d1 in {1,5,A,A/5}:',d1 in (1,5,A,A//5), 'A sqfree:',bool(pari.issquarefree(A)) if r<=11 else 'skip')
    if r==1:
        h,g=d['h'],d['g']; q=(h,-2*g,16*h-16*g); D=4*A
        E=320//4; b0=g+8*h; fD=(E,2*b0,(b0*b0-A)//E)
        for n,B in [(8,2),(-8,2),(40,50),(-40,50)]:
            f=(n,B,(B*B-D)//(4*n))
            print('  ',n,B,'f^2~fD',equiv(compose(f,f),fD,D),'Q~f*(41)',equiv(q,compose(f,(41,0,-A//41)),D),'Q~f*(-41)',equiv(q,compose(f,(-41,0,A//41)),D),'Q~f',equiv(q,f,D))
        # narrow-principal ambiguous forms [s d,0,-A/(s d)], d|A
        triv=[s*int(dd) for dd in pari.divisors(A) for s in (1,-1) if equiv((s*int(dd),0,-A//(s*int(dd))),(1,0,-A),D)]
        print('  trivial ambiguous sd:',triv,' A=',A)
