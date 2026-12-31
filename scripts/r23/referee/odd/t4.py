from base import *
import sys
def amb(A):
    # ambiguous forms of disc 4A: (d,0,-A/d), (2d? ) ; return list of (label,form)
    out=[]
    for d in pari.divisors(A):
        d=int(d); 
        for s in (1,-1): out.append(('(%d,0,%d)'%(s*d,-s*A//d),(s*d,0,-s*A//d)))
        # (2d,2d, (d*d-A)/(2d))? only if integral
    for d in pari.divisors(A):
        d=int(d)
        for s in (1,-1):
          D2=2*d*s
          if (4*d*d-4*A)%(4*D2)==0: out.append(('(%d,%d,.)'%(D2,2*d),(D2,2*d,(4*d*d-4*A)//(4*D2))))
    return out
for r in eval(sys.argv[1]):
    a,b,c=16,1,4
    d=data(a,b,c,r,(17,17)); A,h,g=d['A'],d['h'],d['g']
    Qq=Q((h,-2*g,h*c*c-a*g)); print('r',r,'A',A,'fac',pari.factor(A),'A mod 8',A%8,'h',h%8)
    for n in (8,40):
        for B in range(0,2*n,2):
            if (B*B-4*A)%(4*n): continue
            f=Q((n,B,(B*B-4*A)//(4*n)))
            if not equiv(f*f,Q(formD(d,a,c))): continue
            res=Qq*f**-1
            m=[lab for lab,fm in amb(A) if gcd(*fm)==1 and equiv(res,Q(fm))]
            m2=[lab for lab,fm in amb(A) if gcd(*fm)==1 and equiv(Qq*f,Q(fm))]
            print('  n',n,'B',B,'Q/f ~',m,' Q*f ~',m2)
