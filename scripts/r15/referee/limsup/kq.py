"""Auditor's own code. Elements of O=Z[y], y^2 = t y + n0, stored as (p,q) = p + q y (Fractions allowed)."""
from fractions import Fraction as Fr
from math import isqrt, gcd

def matP(P):
    M=[[1,0],[0,1]]
    for x in P:
        M=[[M[0][0]*x+M[0][1],M[0][0]],[M[1][0]*x+M[1][1],M[1][0]]]
    return M  # [[h,g],[g,h2]]

def runP(U,a,r): return [U]+[a]*(2*r+1)+[U]

class Fld:
    def __init__(s,t,n0):
        s.t=t; s.n0=n0; s.D=t*t+4*n0
    def mul(s,x,z):
        p1,q1=x; p2,q2=z
        return (p1*p2+q1*q2*s.n0, p1*q2+p2*q1+q1*q2*s.t)
    def add(s,x,z): return (x[0]+z[0],x[1]+z[1])
    def sc(s,c,x): return (c*x[0],c*x[1])
    def conj(s,x): return (x[0]+x[1]*s.t, -x[1])  # y' = t - y
    def N(s,x): p,q=x; return p*p+p*q*s.t-s.n0*q*q
    def Tr(s,x): p,q=x; return 2*p+q*s.t
    def integral(s,x): return Fr(x[0]).denominator==1 and Fr(x[1]).denominator==1
    def inv(s,x):
        n=s.N(x); c=s.conj(x); return (Fr(c[0])/n, Fr(c[1])/n)
    def emb(s,x):
        import math
        rD=math.sqrt(s.D); y1=(s.t+rD)/2; y2=(s.t-rD)/2
        return (float(x[0])+float(x[1])*y1, float(x[0])+float(x[1])*y2)

def isqQ(q):
    q=Fr(q)
    if q<0: return False
    a,b=q.numerator,q.denominator
    return isqrt(a)**2==a and isqrt(b)**2==b
def sqrtQ(q): q=Fr(q); return Fr(isqrt(q.numerator),isqrt(q.denominator))

def is_square(F,z):
    """z in K^{x2}?  z = w^2  =>  w^2 - Tr(w) w + N(w)=0, N(w)=+-sqrt(N z), Tr(w)^2 = Tr z + 2N(w)."""
    z=(Fr(z[0]),Fr(z[1]))
    if z[1]==0:
        return isqQ(z[0]) or isqQ(z[0]/F.D)
    Nz=F.N(z)
    if not isqQ(Nz): return False
    n=sqrtQ(Nz)
    for nw in (n,-n):
        T2=F.Tr(z)+2*nw
        if T2>0 and isqQ(T2):
            T=sqrtQ(T2)
            w=((z[0]+nw)/T, z[1]/T)
            if F.mul(w,w)==z: return True
    return False

def setup(U,a,r,t):
    P=runP(U,a,r); (h,g),(_,h2)=matP(P)
    assert (t*g+h2)%h==0
    n0=(t*g+h2)//h
    F=Fld(t,n0)
    beta={-1:(1,0),0:(0,1)}
    for i,x in enumerate(P,1):
        beta[i]=F.add(F.sc(x,beta[i-1]),beta[i-2])
    n=len(P)
    eps=beta[n]
    assert eps==(g,h)
    al=lambda j: beta[2*j-1]; mu=lambda j: beta[2*j]
    return dict(P=P,h=h,g=g,h2=h2,n0=n0,F=F,beta=beta,eps=eps,al=al,mu=mu,n=n)

def t0_of(U,a,r):
    P=runP(U,a,r); (h,g),(_,h2)=matP(P)
    return (-h2*pow(g,-1,h))%h, h, g, h2
