from lib import *
from math import isqrt
for r in [3,6,9,12,15,18]:
    P=[2]+[1]*(2*r+1)+[2]; h,g,h2,t0=tvals(P); t=t0
    D,y,n0=yfield(P,t); d=run_data(P,t)
    fib=[0,1]
    while len(fib)<100: fib.append(fib[-1]+fib[-2])
    ns=[int(d['al'](j).norm()) for j in range(1,r+2)]
    sq=[ (j,n,isqrt(n), fib.index(isqrt(n)) if isqrt(n) in fib else None) for j,n in zip(range(1,r+2),ns) if isqrt(n)**2==n]
    print(r, 'D==formula', D==(fib[2*r+6]-3)**2+4*fib[2*r+4]-4, 'N(1+y)', int((QF(D,1,0)+y).norm()), fib[2*r+5]-1, 'square-norm vertices', sq, 'mid', ns[len(ns)//2], ns[:3])
