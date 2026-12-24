import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,time
sys.path.insert(0,_HERE)
from uni import *
from indec import cf_list
def sqf(D):
    p=2
    while p*p<=D:
        if D%(p*p)==0: return False
        p+=1
    return True
c=[]
for k in range(3,14):
    for t in range(1,260,2):
        D=t*t+2**(k+2)
        if D<3000000 and sqf(D):
            _,_,s=cf_list(D,2)
            if s%2==0 and 6<=s<=30: c.append((s*D**0.5,D,t,k,s))
c.sort(); t0=time.time()
print(len(c),flush=True)
for _,D,t,k,s in c:
    if time.time()-t0>float(sys.argv[1]): break
    t1=time.time(); r=run(D,1); r['t']=t;r['k']=k
    open('fam.jsonl','a').write(json.dumps(r)+'\n')
    print(D,'t',t,'k',k,'s',s,'m2',r['m2'],'ssq',r['best'] and r['best']['ssq'],r['Q'][:s//2],round(time.time()-t1,1),flush=True)
