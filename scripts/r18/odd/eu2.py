import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, random
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
from fractions import Fraction as F
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def analyze(P, show=False):
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; c=S['c']
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    ip=lambda a,b: -det2(tau(a),b)
    V=[S['edges'][k][0] for k in range(c)]+[S['alc']]
    pts=points(S,0)
    m=[k for k in range(c+1) if ip(V[k],V[k])==1]
    res=[]
    for j in range(c):
        al,mu,u=S['edges'][j]
        for X in frames(S,j):
            x1,a,x2=X
            Phi=lambda u1,u2:( (u1*u1+u2*u2)*al[0]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[0], (u1*u1+u2*u2)*al[1]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[1])
            # g_w(u) = ip(w,Phi(u)) : coefficients
            def gform(w):
                A=ip(w,Phi(1,0)); C=ip(w,Phi(0,1)); B2=ip(w,Phi(1,1))-A-C  # =2B
                return A,B2,C
            def N(w):
                A,B2,C=gform(w); return A*C-(B2*B2)//4
            hits=count_frame(S,pts,j,X)
            hitedge=[0]*c
            for hh in hits:
                hitedge[hh[1]]+=1
                if hh[2]==0 and hh[1]>0: hitedge[hh[1]-1]+=1
            U=[N(V[k])==1 for k in range(c+1)]
            exc=[k for k in range(1,c+1) if U[k] and hitedge[k-1]]
            res.append((j,X,exc,U,hitedge,len(set(hits)),[N(V[k]) for k in range(c+1)]))
    return c,m,res
if __name__=='__main__':
    for Ps in sys.argv[1:]:
        P=eval(Ps); c,m,res=analyze(P)
        print(P,'c',c,'middle vertex',m)
        res.sort(key=lambda r:-r[5])
        for r in res[:6]: print(' ',r[:3],'U',[k for k in range(c+1) if r[3][k]],'hitedges',r[4],'G',r[5],'N',r[6])
