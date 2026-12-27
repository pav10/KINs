import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, random
sys.path.insert(0,(_R + '/scripts/r18/ternary'))
from evl import *
from run3 import edges_raw
from wcount import caseA, caseB, shapes, cfv
D=int(sys.argv[1]); u1,u2,u3=map(int,sys.argv[2:5]); n=int(sys.argv[6]) if len(sys.argv)>6 else 30
case=sys.argv[5]
s,E=edges_raw(D); z=QF(D,0,0); o=QF(D,1,0)
def pos(val):
    for k in range(3):
        al,mu,u=E[k]
        d=val-al; t=d.a/mu.a if mu.a!=0 else d.b/mu.b
        if al+mu*t==val and t.denominator==1 and 0<=t<=u: return [0,u1,u1+u3][k]+int(t)
    return None
if case=='A':
    hi=u1+1/float(cfv([u2,u3,u2,u1])); L=list(shapes(0,u1,u1+1,-1e-9,hi)); k=0
else:
    e=1/float(cfv([u2,u1])); L=list(shapes(0,u3,u3+1,-e,u3+e)); k=1
random.seed(2); bad=0
for Y in random.sample(L,min(n,len(L))):
    al,mu,u=E[k]
    G=[[ (al if i==j else z)+mu*Y[i][j] for j in range(3)] for i in range(3)]
    cl,per=classes(D,G,want_values=False)
    # need actual values: recompute per-edge value lists
    pts=set()
    for kk in range(3):
        for v in per[kk]:
            p=pos(v)
            if p is not None: pts.add(p)
    pts.discard(2*u1+u3)
    pred=caseA(u1,u2,u3,Y) if case=='A' else caseB(u1,u2,u3,Y)
    if pts!=pred: bad+=1; print("MISMATCH",Y,sorted(pts),sorted(pred))
print("checked",min(n,len(L)),"mismatches",bad)
