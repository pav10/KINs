import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
from q import *
import thmR
from sympy import factorint
from math import sqrt
def decomposable(Rg,x):
    # search beta=(p,q) tot pos with x-beta tot pos. In embeddings: 0<b1<x1, 0<b2<x2. b1-b2=q*sqrtD
    sD=sqrt(Rg.D); y1=(Rg.t+sD)/2; y2=(Rg.t-sD)/2
    x1=x[0]+x[1]*y1; x2=x[0]+x[1]*y2
    qm=int(max(x1,x2)/sD)+2
    for qq in range(-qm,qm+1):
        # p in range so that p+q y1 in (0,x1)
        lo=int(-qq*y1)-2; hi=int(x1-qq*y1)+2
        if hi-lo>10**6: return None
        for p in range(lo,hi+1):
            b=(p,qq); c=(x[0]-p,x[1]-qq)
            if Rg.totpos(b) and Rg.totpos(c): return b
    return False
for (U,a,b,c,r) in [(2,1,1,1,1),(2,1,1,1,2),(3,2,2,1,1),(5,4,1,2,1),(5,4,1,2,2),(2,1,1,1,4)]:
    P=[U]+[b]+[a,b]*r+[U]
    done=0
    for (t,n0) in ring_for(P,40):
        D=t*t+4*n0
        if t%2==0 or any(e>1 for e in factorint(D).values()): continue
        hyp,fl,pos,ok,vals,Rg=thmR.checkR(P,a,b,c,r,t,n0)
        assert hyp and fl and all(pos) and ok
        res=[decomposable(Rg,v) for v in vals if v[0]+v[1]*t<3*10**5]
        # control: sum of two values must be found decomposable
        ctrl=decomposable(Rg,Rg.add(vals[0],vals[1]))
        print((U,a,b,c,r),'D',D,'t',t,'decomposable flags',res,'control',bool(ctrl))
        done+=1
        if done>=1: break
