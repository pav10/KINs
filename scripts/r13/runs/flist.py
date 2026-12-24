import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""list squarefree D with period s of omega and odd-index partial quotients (edge u's). Fast integer CF."""
import sys
from math import isqrt
def cf_period(D):
    # omega = (P0+sqrt(D))/Q0 ; D=1 mod 4: (1+sqrt D)/2 -> use (1+sqrt(D))/2 with standard algorithm on d=D, P=1,Q=2
    if D%4==1: P,Q=1,2
    else: P,Q=0,1
    r=isqrt(D); a0=(P+r)//Q
    P0,Q0=P,Q; out=[]
    P=a0*Q-P; Q=(D-P*P)//Q
    P1,Q1=P,Q
    while True:
        a=(P+r)//Q; out.append(a)
        P=a*Q-P; Q=(D-P*P)//Q
        if (P,Q)==(P1,Q1): break
    return out
def sqfree_sieve(N):
    s=bytearray([1])*(N+1)
    for p in range(2,isqrt(N)+1):
        for j in range(p*p,N+1,p*p): s[j]=0
    return s
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); smin,smax=int(sys.argv[3]),int(sys.argv[4]); umin=int(sys.argv[5])
    sf=sqfree_sieve(hi)
    for D in range(max(lo,2),hi+1):
        if not sf[D]: continue
        cf=cf_period(D); s=len(cf)
        if smin<=s<=smax:
            us=cf[0::2] if s%2==0 else (cf+cf)[0::2]
            if min(us)>=umin: print(D,s,' '.join(map(str,cf)))
