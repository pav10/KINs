import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Window value count in the small-block regime, s = 6 limit model (a0 -> infinity), CF [a0; u1,u2,u3,u2,u1,2a0].
All values of N on the half-open window [1, eps) lie in the frame span U of a 3-valued window edge (Lemma 3.1);
U carries the pencil P0 = T_E0|U, P1 = T_E1|U, P2 = T_E2|U with P0 + P2 = w P1, w = 2 + u2 u3.
Case A: E0 3-valued, U = E0-frame: P0 = I, Y = E0 shape (G = I + mu0 Y), P1 = (1+u1u2)I - u2 Y, P2 = w P1 - I.
Case B: E1 3-valued, U = E1-frame: P1 = I, Y1 = E1 shape, P0 = I + u2 Y1, P2 = (1+u2u3)I - u2 Y1.
(E2 3-valued is Case A under tau = eps*sigma.)  Positions: global coordinate g along the window,
E0: g = j (0..u1), E1: g = u1 + j, E2: g = u1 + u3 + j; vertex eps (g = 2u1+u3) excluded (belongs to eps W).
Limit positivity: Case A: Y psd (t1 -> 0-), lambda_max(Y) < u1 + 1/[u2;u3,u2,u1];
                  Case B: spectrum(Y1) in (-1/[u2;u1], u3 + 1/[u2;u1]).
Returns the max number of distinct window points over all admissible integral shapes (exact norm-1 enumeration)."""
import sys, itertools
from fractions import Fraction as F
import numpy as np
sys.path.insert(0,(_R + '/src'))
from lattice import lll_gram, enum_short
def cfv(lst):
    x=F(lst[-1])
    for a in reversed(lst[:-1]): x=a+1/x
    return x
def norm1(P):
    Tr,U=lll_gram([list(r) for r in P])
    out=[]
    for nv,wv in enum_short(Tr,1):
        if nv!=1: continue
        out.append(tuple(sum(wv[i]*U[i][j] for i in range(3)) for j in range(3)))
    return out
def qf(P,y): return sum(y[i]*P[i][j]*y[j] for i in range(3) for j in range(3))
def caseA(u1,u2,u3,Y):
    w=2+u2*u3; n=1+u1*u2
    P1=[[ (n if i==j else 0)-u2*Y[i][j] for j in range(3)] for i in range(3)]
    P2=[[ w*P1[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)]
    pts=set(Y[i][i] for i in range(3))
    for y in norm1(P1):
        nn=sum(t*t for t in y); assert (nn-1)%u2==0; pts.add(u1+(nn-1)//u2)
    for y in norm1(P2):
        nn=sum(t*t for t in y); j=F(nn-1-u2*u3, u2*w); assert j.denominator==1; pts.add(u1+u3+int(j))
    pts.discard(2*u1+u3); return pts
def caseB(u1,u2,u3,Y):
    P0=[[ (1 if i==j else 0)+u2*Y[i][j] for j in range(3)] for i in range(3)]
    P2=[[ ((1+u2*u3) if i==j else 0)-u2*Y[i][j] for j in range(3)] for i in range(3)]
    pts=set(u1+Y[i][i] for i in range(3))
    for y in norm1(P0):
        k=-qf(Y,y); pts.add(u1-k)
    for y in norm1(P2):
        nn=sum(t*t for t in y); j=F(nn-1,u2); pts.add(u1+u3+int(j))
    pts.discard(2*u1+u3); return pts
def shapes(dlo,dhi,R,lo,hi):
    for d in itertools.combinations_with_replacement(range(dlo,dhi+1),3):
        for a in range(0,R+1):
            for b in range(0,R+1):
                for c in range(-R,R+1):
                    Y=[[d[0],a,b],[a,d[1],c],[b,c,d[2]]]
                    ev=np.linalg.eigvalsh(np.array(Y,dtype=float))
                    if ev[0]>lo+1e-12 and ev[-1]<hi-1e-12: yield Y
def mW(u1,u2,u3):
    best=(0,None)
    hiA=u1+1/float(cfv([u2,u3,u2,u1]))
    for Y in shapes(0,u1,u1+1,-1e-9,hiA):
        p=caseA(u1,u2,u3,Y)
        if len(p)>best[0]: best=(len(p),('A',Y,sorted(p)))
    e=1/float(cfv([u2,u1]))
    for Y in shapes(0,u3,u3+1,-e,u3+e):
        p=caseB(u1,u2,u3,Y)
        if len(p)>best[0]: best=(len(p),('B',Y,sorted(p)))
    return best
if __name__=="__main__":
    U1,U2,U3=map(int,sys.argv[1:4])
    for u1 in range(1,U1+1):
        for u2 in range(1,U2+1):
            for u3 in range(1,U3+1):
                print(u1,u2,u3,mW(u1,u2,u3),flush=True)
