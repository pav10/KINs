import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Check Lemma 1: for every left frame (j,X) and every A-vertex w=v_k (1<=k<=c) with det g_w = 1,
the form T_w(u) = det(w, Phi(u)) is definite (det>0) when disc X is not a square; and the counting bound."""
import sys, random, math
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
from collections import Counter
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def check(P):
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; c=S['c']
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    ip=lambda a,b: -det2(tau(a),b)
    V=[S['edges'][k][0] for k in range(c)]+[S['alc']]
    pts=points(S,0); out=Counter(); g2max=0
    for j in range(c):
        al,mu,u=S['edges'][j]
        for X in frames(S,j):
            x1,a,x2=X; disc=(x1+x2)**2-4*(x1*x2-a*a); split=math.isqrt(disc)**2==disc
            Phi=[None,None,None]
            Q=lambda u1,u2:((u1*u1+u2*u2)*al[0]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[0], (u1*u1+u2*u2)*al[1]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[1])
            P10,P01,P11=Q(1,0),Q(0,1),Q(1,1)
            def form(f):
                A=f(P10); C=f(P01); B2=f(P11)-A-C; return A,B2,C
            hits=count_frame(S,pts,j,X); nh=len(set(hits)); g2max=max(g2max,nh)
            assert nh<=c+1, (P,j,X)
            for k in range(1,c+1):
                w=V[k]
                A,B2,C=form(lambda x: ip(w,x))
                if 4*A*C-B2*B2==4:
                    tA,tB2,tC=form(lambda x: det2(w,x))
                    dT=4*tA*tC-tB2*tB2
                    out[(split, dT>0)]+=1
                    if not split: assert dT>0,(P,j,X,k)
    return out,g2max,c
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 3)
tot=Counter(); n=0
for t in range(int(sys.argv[2]) if len(sys.argv)>2 else 500):
    h0=random.randint(1,6); half=[random.randint(1,random.choice([3,6,12,20])) for _ in range(h0)]
    P=half+half[::-1]
    o,gm,c=check(P); tot+=o; n+=1
print(n,'palindromes', dict(tot))
