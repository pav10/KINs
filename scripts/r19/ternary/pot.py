"""Potential count for rank-one-type frames (generalised): edge with square S and eps-square R at distance d
admits a frame with values S + m a_i^2 mu (a_1^2+a_2^2+a_3^2 = d/m), m = sqf(d*Q0) | d.  Count per window edge the max
number of distinct interior values; total = 2 * sum (sigma side).  Ignores integrality (C) and class collisions."""
import sys
from math import isqrt
from sq6 import *
def sqfp(n):
    r=1;p=2
    while p*p<=n:
        while n%(p*p)==0: n//=p*p
        if n%p==0: r*=p; n//=p
        p+=1
    return r*n
def best3(n):
    b=0
    for a in range(0,isqrt(n)+1):
        for c in range(a,isqrt(n-a*a)+1):
            r=n-a*a-c*c
            e=isqrt(r)
            if e*e!=r or e<c: continue
            vals={x*x for x in (a,c,e)}-{0,n}
            b=max(b,len(vals))
    return b
def potential(out):
    dl=[sorted(set(abs(j-jj) for j,_ in Sl for jj,_ in Rl)-{0}) for (u,Sl,Rl) in out]
    cands=set()
    for ds in dl:
        for d in ds:
            for m in range(1,d+1):
                if d%m==0 and sqfp(m)==m: cands.add(sqfp(d*m))
    best=(0,None,None)
    for Q0 in cands:
        per=[]
        for ds in dl:
            b=0
            for d in ds:
                m=sqfp(d*Q0)
                if d%m: continue
                b=max(b,best3(d//m))
            per.append(b)
        tot=2*sum(per)
        if tot>best[0]: best=(tot,Q0,per)
    return best,dl
if __name__=="__main__":
    lo,hi,SPER,th=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
    for D in range(lo,hi):
        if D%4 in (0,1): continue
        C=cfper(D,SPER)
        if C is None or len(C)-1!=SPER: continue
        if not sqf(D): continue
        out,eps=scan(D,C)
        b,dl=potential(out)
        if b[0]>=th: print(D,C,dl,b,flush=True)
