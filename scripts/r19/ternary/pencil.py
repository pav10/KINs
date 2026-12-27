"""Single-U pencil search: E0 shape Y (free lattice (O^3, I + mu0 Y)); for every edge E (mod units, s edges)
T_E|Z^3 = p_x A + p_y A*, A = I + a0 Y, A* = Y.  Count edges where it is unimodular (det 1) = 3-frame from Z^3.
Usage: pencil.py D B  (D = 2,3 mod 4)"""
import sys, itertools
import numpy as np
from math import isqrt
from pe import pvecs
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def run(D,B,minc=3,show=True):
    s,E,P=pvecs(D)
    a0=isqrt(D); u1=E[0][2]
    ps=[(int(p[0]),int(p[1])) for p in P]
    sq=D**0.5
    res=[]
    for d in itertools.combinations(range(u1+1),3):
        for y12 in range(0,B+1):
            for y13 in range(0,B+1):
                for y23 in range(-B,B+1):
                    Y=[[d[0],y12,y13],[y12,d[1],y23],[y13,y23,d[2]]]
                    ev=np.linalg.eigvalsh(np.array(Y,dtype=float))
                    # G = I + mu0 Y pos def in both embeddings: 1 + l*(a0 +- sqrt D) > 0
                    if not all(1+l*(a0+sq)>1e-12 and 1+l*(a0-sq)>1e-12 for l in ev): continue
                    cnt=[]
                    for k,(px,py) in enumerate(ps):
                        M=[[px*((1 if i==j else 0)+a0*Y[i][j])+py*Y[i][j] for j in range(3)] for i in range(3)]
                        if det3(M)==1: cnt.append(k)
                    if len(cnt)>=minc:
                        res.append((cnt,Y))
                        if show: print(cnt,Y,flush=True)
    return res
if __name__=="__main__":
    D=int(sys.argv[1]); B=int(sys.argv[2]); minc=int(sys.argv[3]) if len(sys.argv)>3 else 3
    s,E,P=pvecs(D); print("D",D,"s",s,[e[2] for e in E[:s//2]],flush=True)
    r=run(D,B,minc)
    print("found",len(r))
