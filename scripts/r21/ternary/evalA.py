import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, time
R=(_R + '')
for p in (R+'/src',R+'/scripts/r18/ternary',R+'/scripts/r15/rank',R+'/scripts/r19/ternary'):
    sys.path.insert(0,p)
from rqf import QF
from run3 import edges_raw
from tern import classes, check_classical_tp
import wall4
from pm2 import countA, countB, blocksplit, mats, posdef
D=int(sys.argv[1]); u1,u2,u3=map(int,sys.argv[2:5]); case=sys.argv[5]
s,E=edges_raw(D); assert s==6, s
print("edges",[(e[2]) for e in E])
w=2+u2*u3; n=1+u1*u2; z=QF(D,0,0)
def evalY(Y,k):
    al,mu,u=E[k]
    G=[[ (al if i==j else z)+mu*Y[i][j] for j in range(3)] for i in range(3)]
    try:
        cl,per=classes(D,G)
    except Exception as ex: return ("ERR",type(ex).__name__)
    return len(cl),[len(p) for p in per]
res=[]
if case=='A':
    def ok(X): return posdef([[w*X[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)])
    for X in mats(1,n,ok):
        if any((X[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
        c,t,_,_=countA(w,X)
        if c<7: continue
        Y=[[((n if i==j else 0)-X[i][j])//u2 for j in range(3)] for i in range(3)]
        p=wall4.ptsA(u1,u2,u3,Y)
        r=evalY(Y,0); print("A",X,t,"split",blocksplit(X) is not None,"pts",len(p),"classes,per-edge",r,flush=True)
else:
    def ok(M): return posdef([[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)])
    for M in mats(1,w-1,ok):
        if any((M[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
        c,t,_,_=countB(w,M)
        if c<7: continue
        Y=[[(M[i][j]-(1 if i==j else 0))//u2 for j in range(3)] for i in range(3)]
        p=wall4.ptsB(u1,u2,u3,Y)
        r=evalY(Y,1); print("B",M,t,"split",blocksplit(M) is not None,"pts",len(p),"classes,per-edge",r,flush=True)
