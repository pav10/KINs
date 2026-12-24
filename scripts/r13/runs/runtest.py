import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,time
from construct import fields_for, runP
from runlat import *
from sympy import factorint
U,a,b=map(int,sys.argv[1:4]); c=int(round((a//b)**.5)); assert b*c*c==a
for r in range(int(sys.argv[4]),int(sys.argv[5])+1):
    for D,t in fields_for(runP(U,a,b,r),need=1):
        assert all(e==1 for e in factorint(D).values())
        t0=time.time(); fld=field(D); s=fld['s']
        # edge index 1 = first run edge (edge 0 has u=U)
        assert fld['edges'][0]['u']==U and fld['edges'][1]['u']==a
        G,det=runlattice(D,fld,1,c)
        assert det.is_tot_pos()
        cl,pe=count(D,G,fld)
        print('r',r,'D',D,'s',s,'classes',len(cl),'edges hit',sum(1 for x in pe if x),'per-edge',pe,'N(det)',det.norm(),'Neps',fld['Ne'],round(time.time()-t0,1),flush=True)
