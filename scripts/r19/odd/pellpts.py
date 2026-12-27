import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""For P=(1,2,2,1), frame on E_1 with X=[[1,1],[1,2]] (the non-degenerate 'both' lattices of hscan): F(t)=N(det(alpha I+mu X))
as a polynomial in t; list admissible t <= 10^7 with F(t) a square (the Pell set of Theorem H(iii)/24b Thm 2.2)."""
import sys; sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import sail
from math import isqrt
from fractions import Fraction as Fr
P=[1,2,2,1]; S=sail(P); h,g,h2=S['h'],S['g'],S['h2']
al,mu,u=S['edges'][1]; X=(1,1,2)
def mul(a,b,t):  # (p,q)=p+qy, y^2=t y+n0
    n0=Fr(t*g+h2,h); return (a[0]*b[0]+a[1]*b[1]*n0, a[0]*b[1]+a[1]*b[0]+a[1]*b[1]*t)
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def sc(k,a): return (k*a[0],k*a[1])
def F(t):
    n0=Fr(t*g+h2,h)
    P1=add(al,sc(X[0],mu)); P2=add(al,sc(X[2],mu)); off=sc(X[1],mu)
    d=add(mul(P1,P2,t),sc(-1,mul(off,off,t)))
    return d[0]**2+d[0]*d[1]*t-d[1]**2*n0
t0=next(t for t in range(h) if (t*g+h2)%h==0)
print('h,g,h2',h,g,h2,'t0',t0,'F(t) coefficients:',[F(t0+k*h) for k in range(3)])
hits=[]
for k in range(0,10**7//h):
    t=t0+k*h; v=F(t)
    if v>0 and v.denominator==1 and isqrt(int(v))**2==v: hits.append((t,int(v)))
print('admissible t<=1e7 with F(t) square:',hits)
