import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
sys.path.insert(0,_os.path.join(_ROOT, "scripts/r11/sporadic"))
from common import *
for q in (4,6,8):
    A,n=1,3
    B,c0,disc,D,ok=field(A,q,n); g,gc,eta,v1=elems(A,q,n,D,disc)
    one=QF(D,1); w=omega(D); z=QF(D,0)
    G=[[g,z],[z,g*g]]
    x=(eta/g, eta*q/(g*g))
    vecs=[(one,z),(w,z),(z,one),(z,w),x,(w*x[0],w*x[1])]
    rows=[[v[0].a,v[0].b,v[1].a,v[1].b] for v in vecs]
    den=lcm(*[F(c).denominator for r in rows for c in r])
    H=[h for h in hnf([[int(F(c)*den) for c in r] for r in rows]) if any(h)]
    basis=[(QF(D,F(h[0],den),F(h[1],den)),QF(D,F(h[2],den),F(h[3],den))) for h in H]
    cl,pe=exact_sq_classes(D,G,basis)
    print(q,D,ok,"classes",len(cl),pe)
