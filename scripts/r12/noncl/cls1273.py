import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r11/noncl_q2',R+'scripts/r10/noncl',R+'scripts/r9/noncl',R+'src']
from qbuild import *
from xmodel import certify
from nc_complete import edge_info
from rqf import same_square_class
from qbuild import canon_pure, pure_of_norm
D=int(sys.argv[1]); Qd=edge_info(D); dls=edge_deltas(D)
done=False
for n1 in [d for d in range(2,D) if D%d==0]:
    for A0 in canon_pure(n1):
        for B0 in pure_of_norm(D//n1):
            X=Xmat(F(1),A0,B0)
            for k in [i for i in range(len(dls)) if Qd[i]==2]:
                try: er,cl,G,b=certify(D,A,X,dls[k])
                except AssertionError: continue
                print('A',A0,'B',B0,'classes',len(cl),'per edge',[len(e[0]) for e in er])
                for ci,c in enumerate(cl):
                    where=[(i,Qd[i]) for i,e in enumerate(er) for v in e[0] if same_square_class(v,c)]
                    print('  class',ci,'norm',c.norm(),'edges(i,Q):',where)
                done=True; break
            if done: break
        if done: break
    if done: break
