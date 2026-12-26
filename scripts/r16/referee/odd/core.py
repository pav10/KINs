# Independent core: Z[y], y^2 = t y + n0. Elements (a,b) = a + b y, Fractions.
from fractions import Fraction as Fr
from math import isqrt
def matPP(P):
    M=[[1,0],[0,1]]
    for p in P: M=[[M[0][0]*p+M[0][1],M[0][0]],[M[1][0]*p+M[1][1],M[1][0]]]
    return M  # [[h,g],[g,h2]]
class Fld:
    def __init__(s,t,n0):
        s.t=t; s.n0=n0; s.disc=t*t+4*n0
    def mul(s,x,y):
        a,b=x; c,d=y   # (a+by)(c+dy)=ac+(ad+bc)y+bd(ty+n0)
        return (a*c+b*d*s.n0, a*d+b*c+b*d*s.t)
    def add(s,x,y): return (x[0]+y[0],x[1]+y[1])
    def sc(s,k,x): return (k*x[0],k*x[1])
    def norm(s,x):
        a,b=x; return a*a+a*b*s.t-b*b*s.n0
    def sign(s,x,emb):
        # a + b y, y=(t +- sqrt(disc))/2: value = (2a+bt)/2 +- b sqrt(disc)/2
        a,b=x; u=2*a+b*s.t; v=b if emb==0 else -b
        # sign of u + v sqrt(disc)
        if v==0: return (u>0)-(u<0)
        if u>=0 and v>=0: return 1
        if u<=0 and v<=0: return -1
        if u>0: return 1 if u*u>v*v*s.disc else -1
        return 1 if v*v*s.disc>u*u else -1
    def totpos(s,x): return s.sign(x,0)>0 and s.sign(x,1)>0
def sail(P,t):
    M=matPP(P); h,g,h2=M[0][0],M[0][1],M[1][1]
    assert (t*g+h2)%h==0
    n0=(t*g+h2)//h; F=Fld(t,n0)
    n=len(P); Pt=[t]+list(P)
    beta={-1:(1,0),0:(0,1)}
    for i in range(1,n+1): beta[i]=F.add(beta[i-2],F.sc(Pt[i],beta[i-1]))
    return F,beta,(h,g,h2),n0
def t0of(P):
    M=matPP(P); h,g,h2=M[0][0],M[0][1],M[1][1]
    return (-h2*pow(g,-1,h))%h if h>1 else 0, h
