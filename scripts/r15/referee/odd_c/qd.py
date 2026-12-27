# Own exact arithmetic in Q(sqrt d) (element = (x, y) meaning x + y*sqrt(d)), no repo code.
from fractions import Fraction as F
from math import isqrt
class Q:
    __slots__=("d","x","y")
    def __init__(s,d,x,y=0): s.d=d; s.x=F(x); s.y=F(y)
    def __add__(s,o): o=s._c(o); return Q(s.d,s.x+o.x,s.y+o.y)
    __radd__=__add__
    def __sub__(s,o): o=s._c(o); return Q(s.d,s.x-o.x,s.y-o.y)
    def __rsub__(s,o): return s._c(o)-s
    def __neg__(s): return Q(s.d,-s.x,-s.y)
    def __mul__(s,o): o=s._c(o); return Q(s.d,s.x*o.x+s.d*s.y*o.y,s.x*o.y+s.y*o.x)
    __rmul__=__mul__
    def _c(s,o): return o if isinstance(o,Q) else Q(s.d,o,0)
    def conj(s): return Q(s.d,s.x,-s.y)
    def norm(s): return s.x*s.x-s.d*s.y*s.y
    def tr(s): return 2*s.x
    def __truediv__(s,o):
        o=s._c(o); n=o.norm(); c=s*o.conj(); return Q(s.d,c.x/n,c.y/n)
    def __eq__(s,o): o=s._c(o); return s.x==o.x and s.y==o.y
    def __hash__(s): return hash((s.x,s.y))
    def sgn1(s):  # sign of x + y sqrt d (exact)
        return sgn_exact(s.x,s.y,s.d)
    def sgn2(s): return sgn_exact(s.x,-s.y,s.d)
    def totpos(s): return s.sgn1()>0 and s.sgn2()>0
    def __repr__(s): return f"({s.x}+{s.y}r{s.d})"
def sgn_exact(x,y,d):
    # sign of x + y sqrt(d), d>0 nonsquare
    if y==0: return (x>0)-(x<0)
    if x==0: return (y>0)-(y<0)
    if (x>0)==(y>0): return 1 if x>0 else -1
    # opposite signs: compare x^2 vs d y^2
    c=x*x-d*y*y
    if c==0: raise ValueError
    return (1 if x>0 else -1) if c>0 else (1 if y>0 else -1)
def is_rat_square(q):
    q=F(q)
    if q<0: return False
    a,b=q.numerator,q.denominator
    return isqrt(a)**2==a and isqrt(b)**2==b
def is_square_in_K(w):
    """w in Q(sqrt d) nonzero: is w a square in K?"""
    d=w.d
    if w.y==0:
        return is_rat_square(w.x) or is_rat_square(w.x/d)
    n=w.norm()
    if not is_rat_square(n): return False
    rn=F(isqrt(n.numerator),isqrt(n.denominator))
    for s in (rn,-rn):
        p2=(w.x+s)/2
        if p2>0 and is_rat_square(p2):
            p=F(isqrt(p2.numerator),isqrt(p2.denominator))
            q=w.y/(2*p)
            if Q(d,p,q)*Q(d,p,q)==w: return True
    return False
