import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,time,json
from construct import fields_for, runP
from runlat import *
best={}
for (a,b) in [(1,1),(4,1),(2,2),(9,1),(3,3),(8,2)]:
    c=int(round((a//b)**.5))
    for U in range(a+1,2*a+7):
        for r in range(1,6):
            for D,t in fields_for(runP(U,a,b,r),need=5,kmax=60):
                if D>10**13: continue
                fld=field(D); s=fld['s']
                G,det=runlattice(D,fld,1,c)
                if not det.is_tot_pos(): print('INDEF',U,a,b,r,D); continue
                cl,pe=count(D,G,fld)
                rec=dict(U=U,a=a,b=b,r=r,D=D,s=s,classes=len(cl),hit=sum(1 for x in pe if x),Ndet=int(det.norm()))
                open('runvar.jsonl','a').write(json.dumps(rec)+'\n')
                if len(cl)<r+3: print('FEWER',rec,flush=True)
                if s not in best or len(cl)>best[s]['classes']: best[s]=rec; print('best',rec,flush=True)
