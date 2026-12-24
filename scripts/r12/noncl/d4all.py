import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""All valid D4 structures (Thm 19.11) for D; full exact evaluation on every edge. Reports max total classes."""
import sys, json, time, math
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r11/noncl_q2',R+'scripts/r10/noncl',R+'scripts/r9/noncl',R+'src']
from cert import run
from qbuild import canon_pure, pure_of_norm
from einfo import info, cap
D=int(sys.argv[1]); lim=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
s,Qs,us=info(D)
print('D',D,'s',s,'Q',Qs,'u',us,'bound(n=1)',sum(min(u,cap(Q,1)) for Q,u in zip(Qs,us)),flush=True)
divs=[d for d in range(1,D+1) if D%d==0]
best=0; cnt=0; hist={}
t0=time.time()
for n1 in divs:
    n2=D//n1
    for A0 in canon_pure(n1):
        seenB=set()
        for B0 in pure_of_norm(n2):
            from fam import TT, act
            cb=min(act(g,B0) for g in TT)
            if cb in seenB: continue
            seenB.add(cb)
            for sg in (1,-1):
                try: r=run(D,A0,B0,sg,full=True,verbose=False)
                except (AssertionError, IndexError) as e: continue
                if any('values' not in x for x in r['per_edge']): 
                    pe=None
                cnt+=1
                key=(r['full_classes'],tuple(r['full_per_edge']))
                hist[key]=hist.get(key,0)+1
                if r['full_classes']>best:
                    best=r['full_classes']; print('best',best,A0,B0,sg,r['full_per_edge'],'Q2 classes',r['classes_Q2_edges_together'],round(time.time()-t0),flush=True)
                if cnt>=lim: break
            if cnt>=lim: break
print('structures',cnt,'max classes',best)
for k in sorted(hist,reverse=True)[:10]: print(k,hist[k])
