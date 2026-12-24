import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,time
sys.path.insert(0,_HERE)
from uni import *
from indec import cf_list
out=sys.argv[1]; tmax=float(sys.argv[2]); t0=time.time()
for D in map(int,sys.argv[3:]):
    if time.time()-t0>tmax: break
    _,_,s=cf_list(D,2)
    if s%2 or s<4: continue
    t=time.time(); r=run(D,1)
    r['sec']=round(time.time()-t,1)
    open(out,'a').write(json.dumps(r)+'\n')
    print(D,r['s'],'m2',r['m2'],r['nlat'],r['sec'],flush=True)
