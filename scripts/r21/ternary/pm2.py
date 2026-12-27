"""Pure pencil model, counting distinct VALUES (points), not vectors.
Case B (P1 = I): E1 values <-> M(e_i); E0 values <-> |y|^2 (M(y)=1); E2 values <-> |y|^2 (A(y)=1).
   vertex b1: E0 |y|^2=1 == E1 M=1 ; vertex b2: E1 M = w-1 == E2 |y|^2 = 1.
Case A (P0 = I, P1 = X, P2 = wX - I): E0 values <-> X(e_i); E1 <-> |y|^2 (X(y)=1); E2 <-> |y|^2 (P2(y)=1).
   vertex b1: E0 X=1 == E1 |y|^2=1 ; vertex b2: E1 |y|^2 = w-1 == E2 |y|^2 = w-1.
Endpoints (positions 0, 2u1+u3) are counted as ordinary points (superset)."""
import sys
from pm import det3, posdef, n1, qf
def nrm(y): return sum(t*t for t in y)
def blocksplit(M):
    for i in range(3):
        if all(M[i][j]==0 for j in range(3) if j!=i): return i
    return None
def countB(w,M):
    A=[[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)]
    VM=n1(M); VA=n1(A)
    e0={nrm(y) for y in VM}; e1={M[i][i] for i in range(3)}; e2={nrm(y) for y in VA}
    c=len(e0)+len(e1)+len(e2)-(1 in e0)-((w-1) in e1 and 1 in e2)
    return c,(len(e0),len(e1),len(e2)),VM,VA
def countA(w,X):
    P2=[[w*X[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)]
    V1=n1(X); V2=n1(P2)
    e0={X[i][i] for i in range(3)}; e1={nrm(y) for y in V1}; e2={nrm(y) for y in V2}
    c=len(e0)+len(e1)+len(e2)-(1 in e1)-((w-1) in e1 and (w-1) in e2)
    return c,(len(e0),len(e1),len(e2)),V1,V2
def mats(lo,hi,ok):
    """symmetric integer 3x3, lo<=diag<=hi sorted, m12,m13>=0, |mij|<sqrt(mii mjj); ok(M) filter"""
    for d1 in range(lo,hi+1):
     for d2 in range(d1,hi+1):
      for d3 in range(d2,hi+1):
        b12=int((d1*d2)**.5)+1; b13=int((d1*d3)**.5)+1; b23=int((d2*d3)**.5)+1
        for m12 in range(0,b12):
         for m13 in range(0,b13):
          for m23 in range(-b23+1,b23):
            M=[[d1,m12,m13],[m12,d2,m23],[m13,m23,d3]]
            if posdef(M) and ok(M): yield M
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=='B':
        for w in range(int(sys.argv[2]),int(sys.argv[3])+1):
            res={}
            def ok(M): return posdef([[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)])
            for M in mats(1,w-1,ok):
                c,t,VM,VA=countB(w,M)
                if c<7: continue
                i=blocksplit(M); key=(c,t,i is not None); res[key]=res.get(key,0)+1
                if i is None or c>7: print("NONSPLIT/8 B",w,M,t,VM,VA,flush=True)
            print("B w",w,sorted(res.items()),flush=True)
    else:
        C=int(sys.argv[4])
        for w in range(int(sys.argv[2]),int(sys.argv[3])+1):
            res={}
            def ok(X): return posdef([[w*X[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)])
            for X in mats(1,C,ok):
                c,t,V1,V2=countA(w,X)
                if c<7: continue
                i=blocksplit(X); key=(c,t,i is not None); res[key]=res.get(key,0)+1
                if i is None or c>7: print("NONSPLIT/8 A",w,X,t,V1,V2,flush=True)
            print("A w",w,"C",C,sorted(res.items()),flush=True)
