import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from fields import sqf, per
from sympy import factorint
from math import isqrt
def issq(n): return n>=0 and isqrt(n)**2==n
cnt=0;tot=0
mem=[]
for k in range(0,400):
    m=2*k+1; u=5*m+5; t=u*u+1; Dl=t*t+4*u; x=4*m+5; y=m+1
    N1=1+x*t-x*x*u; N2=1+y*t-y*y*u
    tot+=1
    f=factorint(Dl*N1*N2) if k<60 else None
    sq = all(e==1 for e in factorint(Dl).values())
    if not sq: continue
    # class conditions (exact, weaker than squarefreeness of product)
    def bad(n): 
        return issq(n) or (n%Dl==0 and issq(n//Dl))
    conds=[bad(u+1),bad(N1),bad(N2),bad((u+1)*N1),bad((u+1)*N2),issq(N1*N2)]
    if not any(conds): cnt+=1; mem.append((k,u,Dl))
    else: print('fail',k,conds)
print(cnt,tot,mem[:6])
