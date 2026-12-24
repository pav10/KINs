import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
sys.path.insert(0,_os.path.join(_ROOT, "src"))
from fractions import Fraction as F
from rqf import QF, same_square_class, tp_unit
from indec import indecomposables, normalize_unit
from q import *
import thmR
for (P,a,b,c,r,t) in [([2,1,1,1,2],1,1,1,1,39),([2,1,1,1,1,1,2],1,1,1,2,327),([2]+[1]*9+[2],1,1,1,4,751)]:
    n0=[x for x in ring_for(P,60) if x[0]==t][0][1]; D=t*t+4*n0
    hyp,fl,pos,ok,vals,Rg=thmR.checkR(P,a,b,c,r,t,n0)
    assert hyp and fl and all(pos) and ok
    toQF=lambda v: QF(D,F(2*v[0]+v[1]*t,2),F(v[1],2))
    eta=tp_unit(D); ind=indecomposables(D)
    S={ (x.a,x.b) if hasattr(x,'a') else repr(x) for x in ind}
    indn=[normalize_unit(x,eta) for x in ind]
    isin=[any(normalize_unit(toQF(v),eta)==w for w in indn) for v in vals]
    qs=[toQF(v) for v in vals]
    ncl=0; reps=[]
    for q_ in qs:
        if not any(same_square_class(q_,w) for w in reps): reps.append(q_)
    mine=[]
    for v in vals:
        if not any(sqclass_same(Rg,v,w) for w in mine): mine.append(v)
    print('D',D,'r',r,'#indec mod eta (repo):',len(ind),'values in repo indecomposable list:',isin,'classes repo/mine:',len(reps),len(mine))
