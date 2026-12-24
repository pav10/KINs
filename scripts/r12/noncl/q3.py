import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""A2+A2 = maximal order O_3 = Z[z]+Z[z]j of B_{3,inf} (z = zeta_3): self-adjoint similarities X = L_A R_B.
Quaternion p+qj, p,q in Q(sqrt-3) stored as (p0,p1,q0,q1): p = p0+p1*z."""
import sys, itertools, math
from fractions import Fraction as F
def cm(a,b): # (a0+a1 z)(b0+b1 z), z^2=-1-z
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def cc(a): # conj: z -> z^2 = -1-z
    return (a[0]-a[1], -a[1])
def qm(x,y):
    p1,q1=x[:2],x[2:]; p2,q2=y[:2],y[2:]
    a=cm(p1,p2); b=cm(q1,cc(q2)); c=cm(p1,q2); d=cm(q1,cc(p2))
    return (a[0]-b[0],a[1]-b[1],c[0]+d[0],c[1]+d[1])
BAS=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
GA=[[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]]
def pure(a,z): # a*sqrt(-3) + z j ; sqrt-3 = 1+2z
    return (a,2*a,z[0],z[1])
def nrd_pure(a,z): return 3*a*a+z[0]*z[0]-z[0]*z[1]+z[1]*z[1]
def Xmat(c,A,B):
    cols=[]
    for j in range(4):
        q=qm(qm(A,BAS[j]),B); q=[c*x for x in q]
        if any(F(x).denominator!=1 for x in q): return None
        cols.append([int(x) for x in q])
    return [[cols[j][i] for j in range(4)] for i in range(4)]
def pures(n, den=1):
    """all (a,z) in (1/den)Lambda0 with nrd = n (Fraction)."""
    out=[]; N=n*den*den
    if F(N).denominator!=1: return out
    N=int(N); r=math.isqrt(N)+1
    for a in range(-r,r+1):
        m=N-3*a*a
        if m<0: continue
        s=math.isqrt(4*m//3)+2
        for y in range(-s,s+1):
            # x^2 - x y + y^2 = m
            disc=y*y-4*(y*y-m)
            if disc<0: continue
            t=math.isqrt(disc)
            if t*t!=disc: continue
            for x2 in (y+t,y-t):
                if x2%2==0:
                    x=x2//2
                    out.append((F(a,den),(F(x,den),F(y,den))))
    return list(set(out))
