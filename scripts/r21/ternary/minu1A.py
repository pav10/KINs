import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, numpy as np
from fractions import Fraction as F
sys.path.insert(0,(_R + '/scripts/r19/ternary')); sys.path.insert(0,(_R + '/src'))
import wall4
from pm2 import *
W,C=int(sys.argv[1]),int(sys.argv[2]); u2=1
for w in range(3,W+1):
    u3=w-2
    def ok(X): return posdef([[w*X[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)])
    for X in mats(1,C,ok):
        c,t,V1,V2=countA(w,X)
        if c<7 or blocksplit(X) is not None: continue
        ev=np.linalg.eigvalsh(np.array(X,float))
        for u1 in range(1,300):
            n=1+u1; lo=1-1/float(wall4.cfv([1,u3,1,u1]))
            if ev.max()<=n+1e-12 and ev.min()>=lo-1e-12:
                Y=[[(n if i==j else 0)-X[i][j] for j in range(3)] for i in range(3)]
                p=wall4.ptsA(u1,1,u3,Y); print(w,X,t,"min u1",u1,"wall4",len(p),sorted(p),"split",wall4.split(Y)); break
        else: print(w,X,t,"none")
