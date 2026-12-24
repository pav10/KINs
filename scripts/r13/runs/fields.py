import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from rqf import cf_quadratic
def sqf(D):
    r=int(D**.5); return r*r!=D and all(D%(p*p) for p in range(2,r+1))
def per(D):
    P,Q=(1,2) if D%4==1 else (0,1)
    return len(cf_quadratic(P,Q,D)[1])
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); ss=set(map(int,sys.argv[3:]))
    print(' '.join(str(D) for D in range(lo,hi+1) if sqf(D) and per(D) in ss))
