import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Family F_m: D=(2^m+1)(2^m+9), m odd, D squarefree. Lattice: base edge 0 (expected Q=2^m,u=1), X=diag(0,1), C=diag(1,2).
Certifies exactly (evaluate = all T_E'-norm-1 vectors on all s edges) the number m2 of two-value edges."""
import sys,time
sys.path.insert(0,_HERE)
from uni import *
from xi import lat_xi
def sqf(D):
    p=2
    while p*p<=D:
        if D%(p*p)==0: return False
        p+= 1 if p==2 else 2
    return True
for m in map(int,sys.argv[1:]):
    D=(2**m+1)*(2**m+9)
    if not sqf(D): print(m,D,'not squarefree'); continue
    t=time.time(); fld=field(D); e=fld['edges'][0]; s=fld['s']
    Qs=[x['Q'] for x in fld['edges']][:s//2]; us=[x['u'] for x in fld['edges']][:s//2]
    found=False
    for X,C,G0,T,Mmu,c in lattices_n(e,1):
        if X==[[0,0],[0,1]] and C==[[1,0],[0,2]]:
            found=True
            out,d0,ev=lat_xi(fld,e,X,T,Mmu)
            v=[len(set(x for _,x in vs)) for vs in ev]; m2=sum(1 for x in v if x>=2)
            xs=set(str(o[2]) for o in out if o[3].norm()!=0)
            diag=all(True for o in out)
            print('m',m,'D',D,'s',s,'(2m+2=%d)'%(2*m+2),'m2',m2,'log2D %.1f'%(__import__('math').log2(D)),'#Xi',len(xs),'ssq',classes([x for vs in ev for _,x in vs]),'Q',Qs,'u',us,'sec %.1f'%(time.time()-t),flush=True)
    if not found: print('m',m,'D',D,'s',s,'lattice not in model; Q',Qs,'u',us,flush=True)
