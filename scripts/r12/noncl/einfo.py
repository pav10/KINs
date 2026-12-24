import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r9/noncl',R+'src',R+'scripts/r11/noncl_s1']
from edge_nc import edges
def cap(Q,n):
    if Q==1: return {4:12,5:10}.get(n,7)
    if Q==2: return {1:12}.get(n,6)
    if Q==3: return {1:6}.get(n,4)
    return 3
def info(D):
    ed,s=edges(D)
    Qs=[int(abs(mu.norm())) for nu,mu,u in ed]; us=[u for _,_,u in ed]
    return s,Qs,us
if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        s,Qs,us=info(D)
        print(D,'s',s,'Q',Qs,'u',us,'bound n=1:',sum(min(u,cap(Q,1)) for Q,u in zip(Qs,us)),'3s+48',3*s+48)
