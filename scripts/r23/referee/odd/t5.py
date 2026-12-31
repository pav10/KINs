from base import *
import sys
a,b,c=16,1,4
for r in eval(sys.argv[1]):
    d=data(a,b,c,r,(17,17)); A,h,g=d['A'],d['h'],d['g']
    Qq=Q((h,-2*g,h*c*c-a*g)); fD=Q(formD(d,a,c))
    am=Q((41,0,-A//41)) if A%41==0 else None
    res=[]
    for n in (8,-8,40,-40):
        N=abs(n)
        for B in range(0,2*N,2):
            if (B*B-4*A)%(4*N): continue
            f=Q((n,B,(B*B-4*A)//(4*n)))
            if gcd(*[int(x) for x in (n,B,(B*B-4*A)//(4*n))])!=1: continue
            if not equiv(f*f,fD): continue
            res.append((n,B,equiv(Qq,f*am) if am else None, equiv(Qq,f)))
    print('r',r,'A%205',A%205,'digits',len(str(A)),res,flush=True)
