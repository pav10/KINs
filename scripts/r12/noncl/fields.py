import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
sys.path[:0]=[_os.path.join(_ROOT, "src"),_os.path.join(_ROOT, "scripts/r9/noncl")]
from edge_nc import edges
from indec import cf_list
def sqfree(n):
    i=2
    while i*i<=n:
        if n%(i*i)==0: return False
        i+=1
    return True
def s2fields(Dmax):
    out=[]
    for D in range(2,Dmax+1):
        if not sqfree(D): continue
        _,_,s=cf_list(D,2)
        if s!=2: continue
        ed,s=edges(D); nu,mu,u=ed[0]; out.append((D,u,int(-mu.norm())))
    return out
if __name__=='__main__':
    for D,u,k in s2fields(int(sys.argv[1])): print(D,u,k)
