import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, random
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def frames_info(P):
    S=sail(P); pts=points(S,0); c=S['c']
    out=[]
    for j in range(c):
        al,mu,u=S['edges'][j]; s0=det2(mu,al)
        for X in frames(S,j):
            x1,a,x2=X
            hits=count_frame(S,pts,j,X)
            hitedge=[0]*c
            for h in hits:
                hitedge[h[1]]+=1
                if h[2]==0 and h[1]>0: hitedge[h[1]-1]+=1
            unit=[]
            for i in range(c):
                mi=S['edges'][i][1]
                ai=det2(mi,al)//s0; bi=det2(mi,mu)//s0
                d=(ai+bi*x1)*(ai+bi*x2)-(bi*a)**2
                unit.append(d==1)
            exc=[(i,c-1-i) for i in range(c) if unit[i] and hitedge[c-1-i]]
            out.append((j,X,exc,unit,hitedge,len(set(hits))))
    return c,out
random.seed(2)
from collections import Counter
cnt=Counter()
for t in range(1500):
    h0=random.randint(1,5); half=[random.randint(1,random.choice([3,6,12])) for _ in range(h0)]
    P=half+half[::-1]
    c,out=frames_info(P)
    for j,X,exc,unit,he,g in out:
        for (i,k) in exc: cnt[(i-k, i==j)]+=1
print(cnt)
