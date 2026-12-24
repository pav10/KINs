import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Check on every model lattice, every edge E', every frame (v,w) T_E'-orthonormal with distinct values, d != 0:
 (I)  4 d mu'^2 = (T + s*sqrtDelta)^2 - DD*Q^2,  T = Tr(al mu') - A Q, DD = A^2-4B, s = sign with al mu' - al' mu = s sqrtDelta
 (II) 0 < DD*Q^2 < Delta ; DD = (x1-x2)^2 + 4 a^2 (sum of two squares)
 (III) Xi determines (T, W=DD*Q^2): W = Delta + T^2 - 2 Tr(d mu'^2)*... checked via (I)."""
import sys
sys.path.insert(0,_HERE)
from edgemodel import *
from pts import evaluate2
from math import isqrt
lo,hi=int(sys.argv[1]),int(sys.argv[2]); cnt=0;lat=0
for D in range(lo,hi+1):
    r=isqrt(D)
    if r*r==D or any(D%(p*p)==0 for p in range(2,r+1)): continue
    fld=field(D); reps,sig=edge_orbits(fld); Delta=D if D%4==1 else 4*D
    sq=QF(D,0,1) if D%4==1 else QF(D,0,2)
    for ei in reps:
        e=fld['edges'][ei]
        for X,C,G0,T_,Mmu,c in lattices(e):
            lat+=1
            ev,Bf=evaluate2(fld,e,T_,Mmu)
            for j,vs in enumerate(ev):
                e2=fld['edges'][j]; al,mu,Q=e2['al'],e2['mu'],e2['Q']
                P=al*mu.conj(); s=(P-P.conj())/sq; assert s.b==0 and abs(s.a)==1
                for a in range(len(vs)):
                    for b in range(a+1,len(vs)):
                        if vs[a][1]==vs[b][1]: continue
                        bb=Bf(vs[a][0],vs[b][0]); d=vs[a][1]*vs[b][1]-bb*bb
                        if d.norm()==0: continue
                        w=(d-al*al)/mu; A,B=coords(w,al,mu); assert A.denominator==1 and B.denominator==1
                        DD=A*A-4*B; Tt=P.trace()-A*Q
                        lhs=4*d*mu.conj()*mu.conj(); rhs=(QF(D,Tt,0)+s.a*sq)*(QF(D,Tt,0)+s.a*sq)-QF(D,DD*Q*Q,0)
                        assert lhs==rhs,(D,j)
                        assert 0<DD*Q*Q<Delta
                        x1=coords(vs[a][1],al,mu)[1]; x2=coords(vs[b][1],al,mu)[1]; aa=coords(bb,al,mu)[1]
                        assert coords(bb,al,mu)[0]==0 and DD==(x1-x2)**2+4*aa*aa and Tt*Tt<Delta
                        cnt+=1
print('lattices',lat,'frames',cnt,'all OK')
