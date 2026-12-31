from base import *
import sys
a,b,c=16,1,4
for r in eval(sys.argv[1]):
    d=data(a,b,c,r,(17,17)); A,h,g=d['A'],d['h'],d['g']
    Qq=Q((h,-2*g,h*c*c-a*g)); fD=Q(formD(d,a,c))
    fa=pari.factor(A); ps=[int(p) for p in fa[0]]
    n,B=8,[B for B in range(0,16,2) if (B*B-4*A)%32==0 and equiv(Q((8,B,(B*B-4*A)//32))**2,fD)][0]
    f=Q((8,B,(B*B-4*A)//32))
    res=Qq*f**-1; hit=[]
    for dd in pari.divisors(A):
        dd=int(dd)
        for s in (1,-1):
            if equiv(res,Q((s*dd,0,-s*A//dd))): hit.append(s*dd)
    print('r',r,'A=',ps,'residual Q/f8 ~ amb d in',[ [p for p in ps if abs(x)%p==0] for x in hit][:4],flush=True)
