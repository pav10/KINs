import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, numpy as np
sys.path.insert(0,(_R + '/scripts/r19/ternary')); sys.path.insert(0,(_R + '/src'))
import wall4
from pm2 import *
# for nonsplit case-B examples (u2 = 1): minimal u1 with limit bounds spec Y1 in [-e,u3+e], e=1/[1;u1]
W=int(sys.argv[1])
for w in range(3,W+1):
    u3=w-2
    def ok(M): return posdef([[(w if i==j else 0)-M[i][j] for j in range(3)] for i in range(3)])
    for M in mats(1,w-1,ok):
        c,t,VM,VA=countB(w,M)
        if c<7 or blocksplit(M) is not None: continue
        ev=np.linalg.eigvalsh(np.array(M,float)); 
        for u1 in range(1,400):
            e=1/(1+1/u1)
            Y=[[M[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)]
            if ev.min()-1>=-e-1e-12 and ev.max()-1<=u3+e+1e-12 and max([nrm(y) for y in VM+VA])<=1+u1:
                p=wall4.ptsB(u1,1,u3,Y); print(w,M,t,"min u1",u1,"wall4 count",len(p),sorted(p)); break
        else: print(w,M,t,"no u1<400")
