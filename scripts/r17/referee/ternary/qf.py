# independent exact arithmetic in Q(sqrt D): elements (x, y) = x + y sqrt D, Fractions
from fractions import Fraction as Fr
from math import isqrt
class E:
    __slots__=('x','y','D')
    def __init__(s,D,x,y=0): s.D=D; s.x=Fr(x); s.y=Fr(y)
    def __add__(s,o): o=s.c(o); return E(s.D,s.x+o.x,s.y+o.y)
    __radd__=__add__
    def __sub__(s,o): o=s.c(o); return E(s.D,s.x-o.x,s.y-o.y)
    def __rsub__(s,o): return s.c(o)-s
    def __neg__(s): return E(s.D,-s.x,-s.y)
    def __mul__(s,o): o=s.c(o); return E(s.D,s.x*o.x+s.D*s.y*o.y,s.x*o.y+s.y*o.x)
    __rmul__=__mul__
    def c(s,o): return o if isinstance(o,E) else E(s.D,o,0)
    def conj(s): return E(s.D,s.x,-s.y)
    def norm(s): return s.x*s.x-s.D*s.y*s.y
    def tr(s): return 2*s.x
    def inv(s): n=s.norm(); return E(s.D,s.x/n,-s.y/n)
    def __truediv__(s,o): return s*s.c(o).inv()
    def __eq__(s,o): o=s.c(o); return s.x==o.x and s.y==o.y
    def __hash__(s): return hash((s.x,s.y))
    def __repr__(s): return f"{s.x}+{s.y}r{s.D}"
    def sgn(s,k):  # sign of embedding k (k=0: +sqrtD, k=1: -sqrtD), exact
        x,y=s.x,(s.y if k==0 else -s.y)
        # sign of x + y sqrt D
        if y==0: return (x>0)-(x<0)
        if x==0: return (y>0)-(y<0)
        if x>0 and y>0: return 1
        if x<0 and y<0: return -1
        # opposite signs: compare x^2 vs D y^2
        if x*x>s.D*y*y: return 1 if x>0 else -1
        return 1 if y>0 else -1
    def tp(s): return s.sgn(0)>0 and s.sgn(1)>0
def is_rat_sq(q):
    q=Fr(q)
    if q<0: return False
    n,d=q.numerator,q.denominator
    return isqrt(n)**2==n and isqrt(d)**2==d
def rat_sqrt(q): q=Fr(q); return Fr(isqrt(q.numerator),isqrt(q.denominator))
def is_sq(w):
    """w in K^x square in K?"""
    N=w.norm()
    if not is_rat_sq(N): return False
    n=rat_sqrt(N)
    for nn in (n,-n):
        p2=(w.x+nn)/2
        if p2==0:
            # p=0: w = D q^2
            q2=w.x/w.D
            if w.y==0 and is_rat_sq(q2): return True
            continue
        if is_rat_sq(p2):
            p=rat_sqrt(p2); q=w.y/(2*p)
            if p*p+w.D*q*q==w.x: return True
    return False
def nclasses(vals):
    reps=[]
    for v in vals:
        if not any(is_sq(v*r) for r in reps): reps.append(v)
    return len(reps)
def cf_sqrt(D):
    a0=isqrt(D); m,d,a=0,1,a0; out=[]
    while True:
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; out.append(a)
        if a==2*a0: return a0,out
def det(M):
    n=len(M)
    if n==1: return M[0][0]
    return sum(((-1)**j)*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(n))
def tpdef(G):
    return all(det([r[:k] for r in G[:k]]).tp() for k in range(1,len(G)+1))
def bf(G,x,y): n=len(G); return sum((x[i]*G[i][j]*y[j] for i in range(n) for j in range(n)),E(G[0][0].D,0))
def sail_points(D,nper=2):
    """indecomposables (D=2,3 mod 4): semiconvergents alpha_k + t alpha_{k+1}, k odd (incl -1), 0<=t<=u_{k+2}"""
    a0,per=cf_sqrt(D); s=len(per)
    u=lambda i: a0 if i==0 else per[(i-1)%s]
    P={-2:0,-1:1}; Qq={-2:1,-1:0}
    for i in range(0,2*s*nper+3):
        P[i]=u(i)*P[i-1]+P[i-2]; Qq[i]=u(i)*Qq[i-1]+Qq[i-2]
    al=lambda i: E(D,P[i],Qq[i])
    pts=set(); edges=[]
    for k in range(-1,2*s*nper,2):
        mu=al(k+1); L=u(k+2); edges.append((al(k),mu,L,abs(mu.norm())))
        for t in range(L+1): pts.add(al(k)+mu*t)
    return pts,edges,per
