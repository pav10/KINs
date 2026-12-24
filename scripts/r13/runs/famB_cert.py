import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,time
from verify import verify
for k in (1,2,3):
    m=2*k+1; u=5*m+5; t=u*u+1; Dl=t*t+4*u
    X=[[4*m+5,2*m+1],[2*m+1,m+1]]
    t0=time.time()
    print(k,u,Dl,verify(Dl,dict(edge=0,X=X,C=[[1,0],[0,1]]))[:2],round(time.time()-t0,1),flush=True)
