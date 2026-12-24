import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
from einfo import info
from fields import sqfree
out=[]
for D in range(25,int(sys.argv[1]),24):
    if not sqfree(D): continue
    # need prime factors: allow anything, check Q list
    try: s,Qs,us=info(D)
    except Exception as e: continue
    if Qs.count(2)==4 and Qs.count(3)==4:
        print(D,'s',s,'u2',[u for q,u in zip(Qs,us) if q==2][:1],'u3',[u for q,u in zip(Qs,us) if q==3][:1],flush=True)
