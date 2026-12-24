import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys,json,time
sys.path.insert(0,_HERE)
from uni import *
from indec import cf_list
from math import isqrt
def sqf(D):
    p=2
    while p*p<=D:
        if D%(p*p)==0: return False
        p+=1
    return True
reps={}
for a in range(5,26):
    for t in range(1,6000,2):
        D=t*t+2**a
        if D<3*10**7: reps.setdefault(D,[]).append((t,a))
c=[]
for D,v in reps.items():
    if len(v)>=2 and sqf(D):
        _,_,s=cf_list(D,2)
        if s%2==0 and s<=60: c.append((D,s,v))
c.sort(); print(len(c)); t0=time.time()
for D,s,v in c:
    print('cand',D,s,v,flush=True)
for D,s,v in c:
    if time.time()-t0>float(sys.argv[1]): break
    t1=time.time(); r=run(D,1); r['reps']=v
    open('fam2.jsonl','a').write(json.dumps(r)+'\n')
    print(D,v,'s',s,'m2',r['m2'],'ssq',r['best'] and r['best']['ssq'],r['Q'][:s//2],r['u'][:s//2],round(time.time()-t1,1),flush=True)
