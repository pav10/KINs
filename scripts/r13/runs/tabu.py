import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import json,sys
from collections import Counter,defaultdict
c=defaultdict(Counter); best={}; n=0; to=0; maxD=0; k2=defaultdict(Counter)
for f in sys.argv[1:]:
  for l in open(f):
    r=json.loads(l); n+=1
    if r.get('timeout'): to+=1; continue
    maxD=max(maxD,r['D'])
    s=r['s']; c[s][r['Suni']]+=1
    m2=max([p[0] for p in r['pats']],default=0); k2[s][m2]+=1
    if s not in best or r['Suni']>best[s][0]: best[s]=(r['Suni'],r['D'],r['cf'],r['wit']['k'],r['wit']['X'],r['wit']['C'])
print('n',n,'timeouts',to,'maxD',maxD)
for s in sorted(c): print(s,'Suni dist',sorted(c[s].items()),'| max #2-edges dist',sorted(k2[s].items()),'| best',best[s], 'ratio %.2f'%(best[s][0]/s))
