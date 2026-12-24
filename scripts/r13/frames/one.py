import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,glob
sys.path.insert(0,_HERE)
from uni import *
from xi import lat_xi
from fractions import Fraction as F
def ana(r,verbose=True):
    D=r['D']; b=r['best']; fld=field(D); e=fld['edges'][b['edge']]
    for X,C,G0,T,Mmu,c in lattices_n(e,1):
        if X==b['X'] and C==b['C']:
            out,d0,ev=lat_xi(fld,e,X,T,Mmu)
            out=[o for o in out if o[3].norm()!=0]
            s=fld['s']; h=s//2
            # N(f_E)^2 = N(d_E) (n=1)
            rows=sorted(set((j%h,Q,str(x),int(abs(d.norm()))) for j,Q,x,d in out))
            import math
            cs=[math.isqrt(N) for _,_,_,N in rows]
            nx=len(set(x for _,_,x,_ in rows)); nf=len(set(cs)); ned=len(set(j for j,_,_,_ in rows))
            vals=[v for vs in ev for _,v in vs]
            if verbose:
                print('D',D,'s',s,'m2',b['m2'],'edges mod eps',ned,'#Xi',nx,'#N(f)',nf,'d0',d0)
                for (j,Q,x,N),c in zip(rows,cs): print('   edge',j,'Q',Q,'u',fld['edges'][j]['u'],'Nf',c,'Q*Nf',Q*c,'Xi',x)
            return dict(D=D,s=s,m2=b['m2'],ned=ned,nx=nx,nf=nf,nQc=len(set(Q*c for (j,Q,x,N),c in zip(rows,cs))))
if __name__=='__main__':
    want=set(map(int,sys.argv[1:]))
    for f in glob.glob('v_?.jsonl'):
        for l in open(f):
            r=json.loads(l)
            if r['D'] in want: ana(r)
