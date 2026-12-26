import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, random
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
from collections import Counter
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
random.seed(7)
cnt=Counter()
ex=[]
for t in range(1200):
    h0=random.randint(1,5); half=[random.randint(1,random.choice([3,6,12])) for _ in range(h0)]
    P=half+half[::-1]
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; c=S['c']
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    ip=lambda a,b: -det2(tau(a),b)
    V=[S['edges'][k][0] for k in range(c)]+[S['alc']]
    m=[k for k in range(c+1) if ip(V[k],V[k])==1][0]
    pts=points(S,0)
    for j in range(c):
        al,mu,u=S['edges'][j]
        for X in frames(S,j):
            x1,a,x2=X
            Q=lambda u1,u2:((u1*u1+u2*u2)*al[0]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[0], (u1*u1+u2*u2)*al[1]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[1])
            def gform(w):
                A=ip(w,Q(1,0)); C=ip(w,Q(0,1)); B2=ip(w,Q(1,1))-A-C; return A,B2,C
            def N(w):
                A,B2,C=gform(w); return A*C-(B2*B2)//4
            hits=count_frame(S,pts,j,X)
            he=[0]*c
            for hh in hits:
                he[hh[1]]+=1
                if hh[2]==0 and hh[1]>0: he[hh[1]-1]+=1
            for k in range(1,c+1):
                if N(V[k])==1 and he[k-1]:
                    kp=c+1-k
                    w=V[k]; wp=V[kp]
                    cnt[(k-m, kp-m, c%2)]+=1
print(sorted(cnt.items()))
