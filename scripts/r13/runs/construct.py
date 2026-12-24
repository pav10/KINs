import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Fields with omega-CF period (P, last), P palindrome. y=[t;P,y]: M_P=[[p,q],[q,s]], t = -s q^{-1} mod p,
D = t^2+4(tq+s)/p (omega, t odd, D=1 mod 4) or D=(t/2)^2+(tq+s)/p (sqrt D, t even)."""
import sys
from sympy import factorint
from flist import cf_period
def fields_for(P, need=3, kmax=400):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    assert q==r
    t0=(-s*pow(q,-1,p))%p if p>1 else 0
    out=[]
    for k in range(kmax):
        t=t0+k*p
        if t<1: continue
        Bq=(t*q+s)//p; assert (t*q+s)%p==0
        if t%2: D=t*t+4*Bq; ok=(D%4==1)
        else: D=(t//2)**2+Bq; ok=(D%4!=1)
        if not ok: continue
        if any(e>1 for e in factorint(D,limit=10**5).values()): continue
        if cf_period(D)[:-1]!=list(P): continue
        out.append((D,t))
        if len(out)>=need: break
    return out
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
if __name__=='__main__':
    U,a,b=map(int,sys.argv[1:4])
    for r in range(1,int(sys.argv[4])+1):
        print(r,fields_for(runP(U,a,b,r),need=2),flush=True)
