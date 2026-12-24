import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
import sys
from uni import *
from edgemodel import coords
from rqf import same_square_class
D=int(sys.argv[1]); fld=field(D); reps,sig=edge_orbits(fld)
print('eps',fld['eps'],'sig',sig,'reps',reps,'u',[e['u'] for e in fld['edges']],'Q',[e['Q'] for e in fld['edges']])
for i,e in enumerate(fld['edges']): print(i,'al',e['al'],'N',e['al'].norm(),'mu',e['mu'])
for ei in reps:
    e=fld['edges'][ei]
    for X,C,G0,T,Mmu,c in lattices_uni(e):
        ev=evaluate(fld,e,T,Mmu)
        ks=tuple(k for k,_ in ev)
        if sum(1 for k in ks if k==2)>=int(sys.argv[2]):
            allv=[v for _,vs in ev for v in vs]
            reps_=[]
            lab=[]
            for v in allv:
                for j,r in enumerate(reps_):
                    if same_square_class(v,r): lab.append(j); break
                else: reps_.append(v); lab.append(len(reps_)-1)
            print('edge',ei,'X',X,'C',C,'k',ks,'ncls',len(reps_))
            p=0
            for j,(k,vs) in enumerate(ev):
                E=fld['edges'][j]
                out=[]
                for v in vs:
                    y=coords(v,E['al'],E['mu'])
                    out.append((str(v),'j=%s'%y[1],'N=%s'%v.norm(),'cls',lab[p])); p+=1
                print('   E%d'%j,out)
