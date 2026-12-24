import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Pure-Python exact arithmetic in K_a, coordinates in basis (1, phi, theta); phi=a-rho, theta=rho(rho-a)."""
from fractions import Fraction as F
class KF:
    def __init__(s,a):
        s.a=a; s.b=b=2*a+3
    def mulr(s,x,y):  # rho-basis
        a,b=s.a,s.b; c=[F(0)]*5
        for i in range(3):
            for j in range(3): c[i+j]+=x[i]*y[j]
        for d in (4,3):
            k=c[d]; c[d]=0; c[d-1]+=k*(a+b); c[d-2]-=k*a*b; c[d-3]+=k
        return c[:3]
    def to_cmn(s,x):  # rho-basis -> (c,m,n)
        a=s.a; c0,c1,c2=x; return [c0+(c1+a*c2)*a, -(c1+a*c2), c2]
    def from_cmn(s,v):
        a=s.a; c,m,n=v   # c + m(a-rho) + n(rho^2 - a rho)
        return [c+m*a, -m-n*a, n]
    def mul(s,x,y): return s.to_cmn(s.mulr(s.from_cmn(x),s.from_cmn(y)))
