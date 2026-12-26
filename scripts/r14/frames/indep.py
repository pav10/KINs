"""Independent certificate of S >= #classes for the frame lattice G_X = al_1 I + mu_1 X (no R1 code):
explicit vectors X^j e_k and S X^j e_k (S = adj(G) P), edge functionals (Lemma 21.0), own square test."""
import sys, json
from fractions import Fraction as F
from math import isqrt
from lib import tvals, yfield, run_data, QF
def runP(U,a,b,r): return [U]+[b]+[a,b]*r+[U]
def is_sq_Q(q):
    q=F(q)
    if q<0: return False
    return isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator
def is_sq_K(x):
    # x = A + B sqrt D (rational A,B) is a square in K iff N(x) = n^2 and (A+n)/2 or (A-n)/2 is c^2 with ... 
    A,B,D=x.a,x.b,x.D
    if B==0: return is_sq_Q(A) or is_sq_Q(A/D)
    N=A*A-B*B*D
    if not is_sq_Q(N): return False
    n=F(isqrt(N.numerator),isqrt(N.denominator))
    for s in (n,-n):
        c2=(A+s)/2       # (c+d sqrtD)^2 = c^2+Dd^2 + 2cd sqrtD ; c^2 = (A+s)/2
        if c2>0 and is_sq_Q(c2):
            c=F(isqrt(c2.numerator),isqrt(c2.denominator)); d=B/(2*c)
            if c*c+D*d*d==A: return True
    return False
def mat_vec(Mx,v): return [Mx[0][0]*v[0]+Mx[0][1]*v[1], Mx[1][0]*v[0]+Mx[1][1]*v[1]]
def Qv(G,v): return G[0][0]*v[0]*v[0]+G[0][1]*v[0]*v[1]*2+G[1][1]*v[1]*v[1]
def cert(U,a,r,i,m,t):
    ip=a-i; P=runP(U,a,a,r); d=run_data(P,t); D=d['D']; y=d['y']
    al,mu=d['al'],d['mu']; one=QF(D,1,0); z=QF(D,0,0)
    G=[[al(1)+mu(1)*i, mu(1)*m],[mu(1)*m, al(1)+mu(1)*ip]]
    for row in G:
        for e in row: assert e.is_integral()
    det=G[0][0]*G[1][1]-G[0][1]*G[1][0]
    assert G[0][0].is_tot_pos() and det.is_tot_pos()
    unimod = det==d['eps']
    X=[[i,m],[m,ip]]; Xi=[[ip-a+a- a + a - ip + ip - a, m],[m, i-a]]  # X^{-1} = X - aI
    Xi=[[i-a,m],[m,ip-a]]
    # vectors: start e1,e2 at level j=1; levels j=0..r+1
    vecs={}
    base=[[QF(D,1,0),z],[z,QF(D,1,0)]]
    lev={1:base}
    lev[0]=[mat_vec([[QF(D,Xi[0][0]),QF(D,Xi[0][1])],[QF(D,Xi[1][0]),QF(D,Xi[1][1])]],v) for v in base]
    XQ=[[QF(D,X[0][0]),QF(D,X[0][1])],[QF(D,X[1][0]),QF(D,X[1][1])]]
    for j in range(2,r+2): lev[j]=[mat_vec(XQ,v) for v in lev[j-1]]
    vals=[]
    sqrtD=QF(D,0,1); yp=y.conj()
    for j in range(0,r+2):
        mj=mu(j); dl=(QF(D,0,0)-mj.conj())/(y-yp)   # delta_j, Lemma 21.0
        for v in lev[j]:
            x=Qv(G,v); assert x.is_tot_pos() and (dl*x).trace()==1 and dl.is_tot_pos()
            vals.append(x)
    if unimod:
        Pm=[[0,1],[-1,0]]
        adj=[[G[1][1],-G[0][1]],[-G[1][0],G[0][0]]]
        S=[[sum((adj[a_][k]*Pm[k][b_] for k in range(2)),QF(D,0,0)) for b_ in range(2)] for a_ in range(2)]
        eps=d['eps']
        for j in range(0,r+2):
            for v in lev[j]:
                w=mat_vec(S,v); x=Qv(G,w); assert x==eps*Qv(G,v)
                # epsilon * point of E_j lies on edge eps E_j : functional delta_j/eps
                mj=mu(j); dl=(QF(D,0,0)-mj.conj())/(y-yp)/eps
                assert (dl*x).trace()==1
                vals.append(x)
    ncl=0; reps=[]
    for x in vals:
        if not any(is_sq_K(x*c) for c in reps): reps.append(x)
    return dict(unimod=unimod, values=len(vals), classes=len(reps), distinct_values=len(set((v.a,v.b) for v in vals)))
if __name__=='__main__':
    for fn in sys.argv[1:]:
        for line in open(fn):
            R=json.loads(line)
            if R['classes']!=2*R['s']: continue
            m={4:2,6:3,8:4,9:3,10:5,12:6,16:4}[R['a']]
            c=cert(R['U'],R['a'],R['r'],R['i'],m,R['t'])
            print(R['s'],R['D']%10**12,c,flush=True)
