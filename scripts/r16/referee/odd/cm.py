# Independent check of Thm 1 and Cor 1.1 (no repo code). K = Q(sqrt D), D = 1 mod 4 squarefree, N(eps) = -1.
import sys, random, itertools, math
from fractions import Fraction as Fr
from math import isqrt
from sympy import factorint, legendre_symbol, isprime
def qmul(p,q):
    a1,b1,c1,d1=p; a2,b2,c2,d2=q
    return (a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2, a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2)
def LR(A,B):
    Aq=(0,)+tuple(A); Bq=(0,)+tuple(B); cols=[]
    for i in range(4):
        e=[0]*4; e[i]=1; cols.append(qmul(qmul(Aq,tuple(e)),Bq))
    return [[cols[j][i] for j in range(4)] for i in range(4)]
def LA(A):
    Aq=(0,)+tuple(A); cols=[]
    for i in range(4):
        e=[0]*4; e[i]=1; cols.append(qmul(Aq,tuple(e)))
    return [[cols[j][i] for j in range(4)] for i in range(4)]
# K arithmetic, (u,v) = u+v sqrt D
class K:
    def __init__(s,D): s.D=D
    def mul(s,x,y): return (x[0]*y[0]+s.D*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
    def inv(s,x):
        n=x[0]**2-s.D*x[1]**2; return (Fr(x[0])/n, Fr(-x[1])/n)
    def norm(s,x): return x[0]**2-s.D*x[1]**2
    def tr(s,x): return 2*x[0]
    def conj(s,x): return (x[0],-x[1])
    def emb(s,x): r=math.sqrt(s.D); return (float(x[0])+float(x[1])*r, float(x[0])-float(x[1])*r)
    def issq(s,x):
        x=(Fr(x[0]),Fr(x[1])); n=s.norm(x)
        if n<0: return False
        def rsq(q):
            q=Fr(q)
            if q<0: return None
            a,b=isqrt(q.numerator),isqrt(q.denominator)
            return Fr(a,b) if a*a==q.numerator and b*b==q.denominator else None
        m=rsq(n)
        if m is None: return False
        for sg in (1,-1):
            u2=(x[0]+sg*m)/2; u=rsq(u2)
            if u is not None and u!=0:
                v=x[1]/(2*u)
                if (u*u+s.D*v*v, 2*u*v)==x: return True
            if u==0:
                v2=x[0]/s.D; v=rsq(v2)
                if v is not None and (s.D*v*v,0)==x: return True
        return False
def cfy(D):
    # y=(t+sqrt D)/2 reduced, t odd max < sqrt D ; CF of (P+sqrt D)/Q
    r=isqrt(D); t=r if r%2==1 else r-1
    if t*t>D-1: t-=2
    Pn,Qn=t,2; terms=[]; seen={}
    while (Pn,Qn) not in seen:
        seen[(Pn,Qn)]=len(terms)
        a=(Pn+r)//Qn; terms.append(a)
        Pn=a*Qn-Pn; Qn=(D-Pn*Pn)//Qn
    st=seen[(Pn,Qn)]
    return t,terms[st:]   # period starting with t
def setup(D):
    t,per=cfy(D); assert per[0]==t
    P=per[1:]; n=len(P); kf=K(D)
    y=(Fr(t,2),Fr(1,2))
    Pt=[t]+P
    beta={-1:(Fr(1),Fr(0)),0:y}
    for i in range(1,n+1): beta[i]=(beta[i-2][0]+Pt[i]*beta[i-1][0],beta[i-2][1]+Pt[i]*beta[i-1][1])
    eps=beta[n]
    return kf,t,P,beta,eps
def lattice(D,A,B,kf,eps):
    Y=LR(A,B)
    ie=kf.inv(eps)
    def Bv(x,z):
        yx=sum(x[i]*Y[i][j]*z[j] for i in range(4) for j in range(4)); xx=sum(a*b for a,b in zip(x,z))
        return kf.mul((Fr(yx,2),Fr(xx,2)),ie)
    return Y,Bv
def fp(Tm,bound=1):
    # enumerate integer x with x^T T x == 1 (T pos def rational 4x4), brute force via Cholesky bounds
    import numpy as np
    T=np.array([[float(v) for v in r] for r in Tm]); L=np.linalg.cholesky(T)
    n=4; res=[]
    Ti=np.linalg.inv(T)
    lim=[int(math.floor(math.sqrt(Ti[i][i]*bound)+1e-9)) for i in range(n)]
    for x in itertools.product(*[range(-l,l+1) for l in lim]):
        if sum(x)==0 and all(v==0 for v in x): continue
        v=sum(Tm[i][j]*x[i]*x[j] for i in range(4) for j in range(4))
        if v==bound: res.append(x)
    return res
def fp(Tm,bound=1):
    import numpy as np
    n=4; A=np.array([[float(v) for v in r] for r in Tm]); Q=np.zeros((n,n))
    for i in range(n):
        Q[i][i]=A[i][i]
        for j in range(i+1,n): Q[i][j]=A[i][j]/A[i][i]
        for j in range(i+1,n):
            for k in range(j,n):
                A[j][k]-=Q[i][j]*Q[i][k]*Q[i][i]; A[k][j]=A[j][k]
    res=[]; x=[0]*n
    def rec(i,rem):
        if i<0:
            if any(x) and sum(Tm[a][b]*x[a]*x[b] for a in range(n) for b in range(n))==bound: res.append(tuple(x))
            return
        cen=-sum(Q[i][j]*x[j] for j in range(i+1,n)); r=math.sqrt(max(rem,0)/Q[i][i])+1e-7
        for xi in range(math.ceil(cen-r),math.floor(cen+r)+1):
            x[i]=xi; rec(i-1,rem-Q[i][i]*(xi-cen)**2)
        x[i]=0
    rec(n-1,bound+1e-6); return res
import cypari2
_pari=cypari2.Pari()
def fp(Tm,bound=1):
    M=_pari.matrix(4,4,[int(Tm[i][j]) for i in range(4) for j in range(4)])
    r=_pari.qfminim(M,bound,None,0)
    V=r[2]; out=[]
    for k in range(int(_pari.matsize(V)[1])):
        x=tuple(int(V[i,k]) for i in range(4))
        if sum(Tm[a][b]*x[a]*x[b] for a in range(4) for b in range(4))==bound: out+= [x, tuple(-v for v in x)]
    return out
