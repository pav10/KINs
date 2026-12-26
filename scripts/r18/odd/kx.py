import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, random
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def stats(P):
    S=sail(P); pts=points(S,0); c=S['c']
    worst=(-9,None)
    for j in range(c):
        al,mu,u=S['edges'][j]; s0=det2(mu,al)
        for X in frames(S,j):
            x1,a,x2=X
            hits=count_frame(S,pts,j,X)
            hitedge=[0]*c
            for h in hits: hitedge[h[1]]+=1
            # vertex hits: point labelled once; but a vertex alpha_{i+1}=(i,u_i) also on edge i+1 as (i+1,0)
            # points() dict overwrote: vertex alpha_{i+1} stored as ('L',i+1,0) for i+1<c
            # mark edge i also hit if hit at (i+1,0)
            for h in hits:
                if h[2]==0 and h[1]>0: hitedge[h[1]-1]+=1
            unit=[]
            for i in range(c):
                mi=S['edges'][i][1]
                ai=det2(mi,al)//s0; bi=det2(mi,mu)//s0
                d=(ai+bi*x1)*(ai+bi*x2)-(bi*a)**2
                unit.append(d==1)
            X1=sum(1 for i in range(c) if unit[i] and hitedge[c-1-i])
            X2=sum(1 for i in range(c) if unit[i] and c-i<c and hitedge[c-i])
            if X1>worst[0]: worst=(X1,X2,j,X,len(set(hits)),unit,hitedge)
    return c,worst
random.seed(1)
cnt={}
Ps=[]
for t in range(3000):
    h0=random.randint(1,5); half=[random.randint(1,random.choice([3,6,12])) for _ in range(h0)]
    Ps.append(half+half[::-1])
Ps+= [[10,4,4,10],[5,4,5,5,4,5],[8,4,4,4,4,4,8,8,4,4,4,4,4,8],[1,4,4,5,5,4,4,1]]
for P in Ps:
    c,w=stats(P)
    cnt[w[0]]=cnt.get(w[0],0)+1
    if w[0]>=2: print(P,c,w)
print(cnt)
