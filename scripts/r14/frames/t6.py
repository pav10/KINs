from lib import *
from sympy import factorint
for r in range(1,28):
    P=[2]+[1]*(2*r+1)+[2]; h,g,h2,t0=tvals(P)
    t=t0; assert t==h-3
    D,y,n0=yfield(P,t)
    f=factorint(D, limit=10**6)
    sq={p:e for p,e in f.items() if e>1}
    print(r, 't%2',t%2, 'D%4',D%4, 'sq', sq)
