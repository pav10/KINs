import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""find squarefree D whose omega-CF period has a run  U,b,(a,b)^r,U'  (u-positions U,a..a,U'; U,U'>a; a=b c^2)."""
import sys
from math import isqrt
from flist import cf_period, sqfree_sieve
def runs(cf):
    s=len(cf); p=cf if s%2==0 else cf+cf
    n=len(p)//2; us=[p[2*j] for j in range(n)]; bs=[p[2*j+1] for j in range(n)]
    best=None
    for st in range(n):
        a=us[st]; b=bs[(st-1)%n]
        if a%b or isqrt(a//b)**2!=a//b: continue
        if us[(st-1)%n]<=a: continue
        r=0
        while r<n and us[(st+r)%n]==a and bs[(st+r-1)%n]==b: r+=1
        if r>=n: continue
        if bs[(st+r-1)%n]!=b or us[(st+r)%n]<=a: continue
        if best is None or r>best[0]: best=(r,a,b,st)
    return best
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); sf=sqfree_sieve(hi); rec={}
    for D in range(lo,hi+1):
        if not sf[D]: continue
        cf=cf_period(D)
        if len(cf)<6: continue
        b=runs(cf)
        if b:
            key=(b[1],b[2],b[0])
            if key not in rec: rec[key]=(D,len(cf),cf if len(cf)<40 else None)
    for k in sorted(rec): print(k,rec[k])
