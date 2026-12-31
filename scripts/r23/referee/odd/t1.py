from base import *
import random
cases=[(16,1,4,r,(17,17)) for r in (1,6)]+[(9,9,1,1,(V,V)) for V in (12,14,15,17)]+[(4,4,1,2,(V,V)) for V in (5,7,8)]+[(8,2,2,1,(V,V)) for V in (9,11,13)]+[(4,4,1,1,(7,1,1,7)),(9,9,1,0,(10,10))]
for (a,b,c,r,X) in cases:
    d=data(a,b,c,r,X); A=d['A']
    if isqrt(A)**2==A: continue
    q=Q((d['h'],-2*d['g'],d['h']*c*c-a*d['g'])); fd=Q(formD(d,a,c))
    r1=equiv(q*q,fd**-1); r2=equiv(q*q,fd)
    print((a,b,c,r,X),'A~',len(str(A)),'qq~D^-1',r1,'qq~D',r2,'l',d['l'],flush=True)
