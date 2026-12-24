import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,time,json
from construct import fields_for, runP
from runlat import *
from sympy import factorint
U,a,b=map(int,sys.argv[1:4]); c=int(round((a//b)**.5)); assert b*c*c==a
need=int(sys.argv[6]); out=sys.argv[7]
for r in range(int(sys.argv[4]),int(sys.argv[5])+1):
    for D,t in fields_for(runP(U,a,b,r),need=need):
        assert all(e==1 for e in factorint(D).values())
        t0=time.time(); fld=field(D); s=fld['s']
        assert s==2*r+4 and fld['edges'][0]['u']==U and fld['edges'][1]['u']==a
        G,det=runlattice(D,fld,1,c)
        assert det.is_tot_pos()
        cl,pe=count(D,G,fld)
        rec=dict(U=U,a=a,b=b,r=r,D=D,t=t,s=s,classes=len(cl),edges_hit=sum(1 for x in pe if x),per_edge=pe,Ndet=int(det.norm()),Neps=fld['Ne'],sec=round(time.time()-t0,1))
        open(out,'a').write(json.dumps(rec)+'\n')
        print({k:v for k,v in rec.items() if k!='per_edge'},flush=True)
