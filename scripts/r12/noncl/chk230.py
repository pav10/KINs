import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
from s2nc import *
from lattice import enum_short_reduced, vec_value
D=230
fd=FieldData(D); two=QF(D,2); half=F(1,2)
ed,s=edges(D); nu,mu,u=ed[0]
print('edges() :',[(str(a),str(b),c) for a,b,c in ed])
al=nu+mu; be=nu+mu*2; b2=QF(D,1)
G2=[[al*two,b2],[b2,be*two]]; G=[[al,b2*half],[b2*half,be]]
basis=overlattice_basis(fd,G2,[])
print('basis',[[str(x) for x in b] for b in basis])
for dlt in edge_deltas(D):
    T2=[[int((dlt*Bform(G2,basis[a],basis[b])).trace()) for b in range(4)] for a in range(4)]
    import cypari2; pari=cypari2.Pari()
    print('delta',dlt,'norm*Delta',dlt.norm()*920,'det',pari.matdet(pari.matrix(4,4,[x for r in T2 for x in r])), 'T2',T2)
    for nv,vv in enum_short_reduced(T2,2):
        print('   root',vv,'value',vec_value(D,G,basis,vv))
