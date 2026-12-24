import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Run lattice: edge E={al+j mu, 0<=j<=u}, G_c = [[al, c mu],[c mu, al+u mu]] (free, basis e1,e2).
Exact count of square classes of indecomposables (R1 code lattice.exact_sq_classes)."""
import sys,time
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from edgemodel import field
from lattice import exact_sq_classes
from rqf import QF
from flist import cf_period
from runs import runs
def runlattice(D, fld, j, c):
    e=fld['edges'][j]; al,mu,u=e['al'],e['mu'],e['u']
    cm=QF(D,c,0)*mu
    G=[[al,cm],[cm,al+QF(D,u,0)*mu]]
    det=G[0][0]*G[1][1]-cm*cm
    return G,det
def count(D,G,fld):
    one=QF(D,1,0); z=QF(D,0,0); th=fld['th']
    basis=[(one,z),(z,one),(th,z),(z,th)]
    return exact_sq_classes(D,G,basis)
if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        cf=cf_period(D); s=len(cf); b=runs(cf); fld=field(D)
        r,a,bb,st=b; c=int(round((a//bb)**.5))
        t=time.time()
        res=[]
        for j in range(st, st+r):
            G,det=runlattice(D,fld,j%len(fld['edges']),c)
            if not det.is_tot_pos(): res.append('indef'); continue
            cl,pe=count(D,G,fld); res.append((len(cl),sum(1 for x in pe if x),'detN',det.norm()))
        print(D,'s',s,'run (r,a,b)',(r,a,bb),'c',c,res,round(time.time()-t,1),flush=True)
