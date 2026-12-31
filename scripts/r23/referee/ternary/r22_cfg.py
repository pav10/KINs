import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
_R=(_R + '')
"""List all exact 7-value window configurations (case A: E0 frame, case B: E1 frame, case C: E2 frame = tau(A))
for a fixed s=6 field; for each: Gram G (on OU = O^3), window value classes, det, diagonal for Hasse."""
import sys, pickle
R=(_R + '')
for p in (R+'/src',R+'/scripts/r18/ternary',R+'/scripts/r15/rank',R+'/scripts/r19/ternary',R+'/scripts/r21/ternary'):
    sys.path.insert(0,p)
from rqf import QF, same_square_class
from run3 import edges_raw
from tern import classes, check_classical_tp
from pm2 import countA, countB, blocksplit, mats, posdef
D=int(sys.argv[1]); u1,u2,u3=map(int,sys.argv[2:5])
s,E=edges_raw(D); assert s==6
assert [e[2] for e in E][:3]==[u1,u3,u1], [e[2] for e in E]
w=2+u2*u3; n=1+u1*u2; z=QF(D,0,0)
al0,mu0,_=E[0]; b1,mu1,_=E[1]
# eps = alpha of edge index 3 (E[3][0]) should be eps
eps=E[3][0]
def sig(x): return QF(D,x.a,-x.b)
def winvals(G):
    cl,per=classes(D,G)
    vals=[v for k in range(3) for v in per[k]]
    wc=[]
    for v in vals:
        if not any(same_square_class(v,c) for c in wc): wc.append(v)
    return wc,[len(p) for p in per]
out=[]
def ok(X): return posdef([[w*X[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)])
for X in mats(1,n,ok):
    if any((X[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
    c,t,_,_=countA(w,X)
    if c<7: continue
    Y=[[((n if i==j else 0)-X[i][j])//u2 for j in range(3)] for i in range(3)]
    G=[[(al0 if i==j else z)+mu0*Y[i][j] for j in range(3)] for i in range(3)]
    try: check_classical_tp(G)
    except AssertionError: continue
    wc,pe=winvals(G)
    if len(wc)>=7:
        out.append(('A',X,blocksplit(X) is not None,G,wc,pe)); print('A',X,'split',blocksplit(X) is not None,len(wc),pe,flush=True)
        Gc=[[eps*sig(G[i][j]) for j in range(3)] for i in range(3)]
        wc2,pe2=winvals(Gc)
        out.append(('C',X,blocksplit(X) is not None,Gc,wc2,pe2)); print('C',X,len(wc2),pe2,flush=True)
def okB(M): return posdef([[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)])
for M in mats(1,w-1,okB):
    if any((M[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
    c,t,_,_=countB(w,M)
    if c<7: continue
    Y=[[(M[i][j]-(1 if i==j else 0))//u2 for j in range(3)] for i in range(3)]
    G=[[(b1 if i==j else z)+mu1*Y[i][j] for j in range(3)] for i in range(3)]
    try: check_classical_tp(G)
    except AssertionError: continue
    wc,pe=winvals(G)
    if len(wc)>=7:
        out.append(('B',M,blocksplit(M) is not None,G,wc,pe)); print('B',M,'split',blocksplit(M) is not None,len(wc),pe,flush=True)
pickle.dump((D,(u1,u2,u3),[(c[0],c[1],c[2],[[ (g.a,g.b) for g in r] for r in c[3]],[(v.a,v.b) for v in c[4]],c[5]) for c in out],(eps.a,eps.b)),open('cfg_%d.pkl'%D,'wb'))
print("total",len(out))
