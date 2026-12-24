import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""All valid D4 structures for D (2 and 3 split, norm -2 and -3 elements): values on Q=2 and Q=3 edges, total classes.
Decides (for this D) whether D4 at Q=2 coexists with A2^2 (6 values) at Q=3."""
import sys, json, time, math
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r11/noncl_q2',R+'scripts/r10/noncl',R+'scripts/r9/noncl',R+'src']
from cert import run
from qbuild import canon_pure, pure_of_norm
from fam import TT, act
from einfo import info, cap
for D in map(int,sys.argv[1:]):
    s,Qs,us=info(D)
    bound=sum(min(u,cap(Q,1)) for Q,u in zip(Qs,us))
    hist={}; best=0; t0=time.time(); cnt=0
    for n1 in [d for d in range(1,D+1) if D%d==0]:
        n2=D//n1
        for A0 in canon_pure(n1):
            seenB=set()
            for B0 in pure_of_norm(n2):
                cb=min(act(g,B0) for g in TT)
                if cb in seenB: continue
                seenB.add(cb)
                for sg in (1,-1):
                    try: r=run(D,A0,B0,sg,full=True,verbose=False)
                    except (AssertionError, IndexError): continue
                    cnt+=1
                    pe=r['full_per_edge']   # order = edge_deltas order; Q via nc_complete.edge_info
                    from nc_complete import edge_info
                    Qd=edge_info(D)
                    q2=tuple(sorted(pe[i] for i in range(len(pe)) if Qd[i]==2)); q3=tuple(sorted(pe[i] for i in range(len(pe)) if Qd[i]==3))
                    oth=tuple(sorted([pe[i] for i in range(len(pe)) if Qd[i]>3],reverse=True)[:6])
                    key=(r['full_classes'],q2,q3,sum(pe)); hist[key]=hist.get(key,0)+1
    print('D',D,'s',s,'structures',cnt,'per-edge bound(n=1)',bound,'3s+48',3*s+48,'sec',round(time.time()-t0))
    for k in sorted(hist,reverse=True)[:6]: print('   classes,Q2 vals,Q3 vals,sum of values:',k,hist[k])
    sys.stdout.flush()
