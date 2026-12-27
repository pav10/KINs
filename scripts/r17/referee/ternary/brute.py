# sanity: sail_points == brute-force indecomposables (trace <= T) for small D
from qf import *
from math import isqrt
def tps(D,T):
    out=[]
    for x in range(1,T//2+1):
        ymax=isqrt((x*x)//D+1)+1
        for y in range(-ymax,ymax+1):
            e=E(D,x,y)
            if e.tp(): out.append(e)
    return out
for D in (2,3,6,7,11,14,38,41,58,170):
    T=60
    L=tps(D,T); S=set(L)
    dec=set()
    for a in L:
        for b in L:
            c=a+b
            if c in S: dec.add(c)
    ind={e for e in L if e not in dec}
    pts,edges,per=sail_points(D,6)
    sp={p for p in pts if p.tr()<=T}
    print(D,per,len(ind),ind==sp)
print('---')
for D in (2,7,38,58):
    T=60; L=tps(D,T); S=set(L)
    dec={a+b for a in L for b in L if a+b in S}
    ind={e for e in L if e not in dec}
    pts,edges,per=sail_points(D,6)
    allp=pts|{p.conj() for p in pts}
    sp={p for p in allp if p.tr()<=T}
    print(D,ind==sp, [p for p in ind^sp][:5])
