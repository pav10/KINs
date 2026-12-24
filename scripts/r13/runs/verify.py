import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Exact independent check (R1 code: lattice.exact_sq_classes) of a model witness (edge, X, C)."""
import sys, json
sys.path.insert(0,_os.path.join(_ROOT, "src")); sys.path.insert(0,_HERE)
from edgemodel import field, mm
from complete import FieldData, DiscModule, overlattice_basis, class_count
from lattice import exact_sq_classes, hnf
from rqf import QF
from fractions import Fraction as F
def verify(D, wit):
    fld=field(D); e=fld['edges'][wit['edge']]; X=wit['X']; C=wit['C']
    al,mu,th=e['al'],e['mu'],fld['th']
    G=[[al+X[0][0]*mu, X[0][1]*mu],[X[1][0]*mu, al+X[1][1]*mu]]
    # M = L + P, P = P0 C^{-1}, P0 spanned by w_j = theta v_j - sum_i N_ij v_i (coordinates in K^2 wrt v1,v2)
    t1,t2=e['t1'],e['t2']
    N=[[t1*(i==j)+t2*X[i][j] for j in range(2)] for i in range(2)]
    one=QF(D,1,0); z=QF(D,0,0)
    w=[tuple((th if i==j else z)-QF(D,N[i][j],0) for i in range(2)) for j in range(2)]
    c=C[0][0]*C[1][1]-C[0][1]*C[1][0]; Ci=[[C[1][1],-C[0][1]],[-C[1][0],C[0][0]]]
    p=[tuple(sum((QF(D,F(Ci[i][j],c),0)*w[i][k] for i in range(2)),z) for k in range(2)) for j in range(2)]
    vecs=[(one,z),(z,one)]+p
    vecs=vecs+[(th*v[0],th*v[1]) for v in vecs]
    rows=[[v[0].a,v[0].b,v[1].a,v[1].b] for v in vecs]
    den=1
    from math import gcd
    for r in rows:
        for x in r:
            d=F(x).denominator; den=den*d//gcd(den,d)
    H=hnf([[int(F(x)*den) for x in r] for r in rows]); assert len(H)==4
    basis=[(QF(D,F(h[0],den),F(h[1],den)),QF(D,F(h[2],den),F(h[3],den))) for h in H]
    # O-stable and classical checks are implied by HNF rank 4 + integrality asserted inside exact_sq_classes (trace forms)
    cl,pe=exact_sq_classes(D,G,basis)
    detL=(G[0][0]*G[1][1]-G[0][1]*G[1][0])
    return len(cl),pe,[str(x) for x in cl],str(detL),c
if __name__=='__main__':
    for l in open(sys.argv[1]):
        r=json.loads(l)
        if r['S2']>=int(sys.argv[2]):
            n,pe,cl,dl,c=verify(r['D'],r['wit'])
            print(r['D'],'s',r['s'],'S2 model',r['S2'],'exact recount',n,'per-edge',pe,'det L',dl,'index c',c,'X',r['wit']['X'],'edge',r['wit']['edge'],'OK' if n==r['S2'] else 'MISMATCH')
            if len(sys.argv)>3: print('   classes',cl)
