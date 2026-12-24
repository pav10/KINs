import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Common-divisor lemma check (field arithmetic only, no lattice code): rho=(T+sqrtDelta+w)/2, rhobar=(T+sqrtDelta-w)/2.
Count edges E (mod (O^x)^2, all s) such that some unit multiple... precisely: mu_E' eps^k | rho and rhobar for some k
(then +-rho/(mu' eps^k), +-rhobar/(mu' eps^k) are two distinct points of the edge eps^-k... E)."""
import sys
sys.path.insert(0,_HERE)
from edgemodel import *
def cnt(D,T,w):
    fld=field(D); sq=QF(D,0,1) if D%4==1 else QF(D,0,2)
    rho=(QF(D,T+w,0)+sq)*F(1,2); rb=(QF(D,T-w,0)+sq)*F(1,2)
    assert rho.is_integral() and rb.is_integral()
    hits=[]
    for j,e in enumerate(fld['edges']):
        mu=e['mu'].conj(); al=e['al']
        a=rho/mu; b=rb/mu
        # divisibility is unit-invariant
        if a.is_integral() and b.is_integral():
            # which unit translate: find k with eps^k*a on edge: Tr(dlt * x)=1, x>>0
            ok=False
            for sgn in (1,-1):
                x=a*sgn; y=b*sgn
                # the pair lies on edge eps^(2k)E for the k making dlt-trace 1; edges mod (O^x)^2 -> rescale by eps^2 powers
                u=fld['eps']*fld['eps']
                for k in range(-3*fld['s']-5,3*fld['s']+6):
                    uk=QF(D,1,0)
                    for _ in range(abs(k)): uk=uk*(u if k>0 else u.inv())
                    xx=x*uk; yy=y*uk
                    if xx.is_tot_pos() and (e['dlt']*xx).trace()==1 and yy.is_tot_pos() and (e['dlt']*yy).trace()==1: ok=True;break
                if ok: break
            hits.append((j,e['Q'],ok))
    return fld['s'],hits
for D,T,w in [(1353,3,32),(17673,3,128),(7081,35,48),(7081,5,72),(561,15,8),(2337,15,32)]:
    s,h=cnt(D,T,w); print(D,'T',T,'w',w,'s',s,'edges with mu_E\'|rho,rhobar:',len(h),'on-edge:',sum(1 for x in h if x[2]),[x[1] for x in h])
