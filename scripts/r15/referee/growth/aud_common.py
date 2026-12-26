# Independent auditor code (no repo / author imports). Elements of Q(sqrt D): (a,b) = a + b sqrt D.
from fractions import Fraction as F
from math import isqrt
import sympy

def mul(x,y,D): return (x[0]*y[0]+D*x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def add(x,y): return (x[0]+y[0], x[1]+y[1])
def sc(c,x): return (c*x[0], c*x[1])
def conj(x): return (x[0], -x[1])
def nrm(x,D): return x[0]*x[0]-D*x[1]*x[1]
def tr(x): return 2*x[0]
def pos(x,D):
    a,b=F(x[0]),F(x[1])
    # a + b sqrt D > 0 exactly
    if b==0: return a>0
    if a>=0 and b>=0: return True
    if a<=0 and b<=0: return False
    if a>0: return a*a > D*b*b
    return D*b*b > a*a
def totpos(x,D): return pos(x,D) and pos(conj(x),D)
def is_qsq(q):
    q=F(q)
    if q<=0: return False
    n,d=q.numerator,q.denominator
    return isqrt(n)**2==n and isqrt(d)**2==d
def qsqrt(q):
    q=F(q); return F(isqrt(q.numerator), isqrt(q.denominator))
def is_Ksq(x,D):
    a,b=F(x[0]),F(x[1])
    if b==0: return is_qsq(a) or is_qsq(a/D)
    N=nrm(x,D)
    if not is_qsq(N): return False
    n=qsqrt(N)
    for c2 in ((a+n)/2,(a-n)/2):
        if c2>0 and is_qsq(c2):
            c=qsqrt(c2); d=b/(2*c)
            if c*c+D*d*d==a and 2*c*d==b: return True
    return False
def cont(seq):
    # continuant matrix of [[P,1],[1,0]] product -> [[K(P1..Pn), K(P1..Pn-1)],[K(P2..Pn),K(P2..Pn-1)]]
    M=[[1,0],[0,1]]
    for p in seq:
        M=[[M[0][0]*p+M[0][1], M[0][0]],[M[1][0]*p+M[1][1], M[1][0]]]
    return M
def family(P):
    """y=[t;P,y]. Returns h,g,h2,t0 with y^2=t y+n0 integral iff t = t0 mod h."""
    M=cont(P)  # [[h, *],[*, *]] ; [0;P] = g/h
    h=M[0][0]; g=M[1][0]; h2=M[1][1]
    assert M[0][1]==g and h*h2-g*g==-1, (M,)
    # n0=(t g + h2)/h integral
    t0=[t for t in range(h) if (t*g+h2)%h==0]
    assert len(t0)==1
    return h,g,h2,t0[0]
def sail(P,t,D):
    """y=(t+sqrtD)/2, beta_-1=1, beta_0=y, beta_i=P_i beta_{i-1}+beta_{i-2}; returns list beta[-1..n] as dict"""
    y=(F(t,2),F(1,2))
    assert nrm(y,D)*1 == F(t*t-D,4)
    beta={-1:(F(1),F(0)),0:y}
    for i,p in enumerate(P,1):
        beta[i]=add(sc(p,beta[i-1]),beta[i-2])
    return y,beta
def squarefree(n):
    return all(e==1 for e in sympy.factorint(n).values())
