import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
# own exact arithmetic in Z[y], y^2 = t y + n0. element = (x,z) = x + z y (ints)
from math import isqrt, gcd
import random, itertools
class R:
    def __init__(s,t,n0): s.t=t; s.n0=n0; s.D=t*t+4*n0
    def mul(s,a,b): # (a0+a1 y)(b0+b1 y)
        return (a[0]*b[0]+a[1]*b[1]*s.n0, a[0]*b[1]+a[1]*b[0]+a[1]*b[1]*s.t)
    def add(s,a,b): return (a[0]+b[0],a[1]+b[1])
    def sc(s,k,a): return (k*a[0],k*a[1])
    def conj(s,a): return (a[0]+a[1]*s.t,-a[1])
    def norm(s,a): return a[0]*a[0]+a[0]*a[1]*s.t-a[1]*a[1]*s.n0
    def tr(s,a): return 2*a[0]+a[1]*s.t
    def totpos(s,a): return s.norm(a)>0 and s.tr(a)>0
    def sign1(s,a): # sign of a at embedding y -> (t+sqrtD)/2 : 2a0+a1 t + a1 sqrtD
        A=2*a[0]+a[1]*s.t; B=a[1]
        if B==0: return (A>0)-(A<0)
        if A>=0 and B>0: return 1
        if A<=0 and B<0: return -1
        l=A*A; r_=B*B*s.D
        if A>0: return 1 if l>r_ else -1   # B<0
        return 1 if r_>l else -1          # A<0,B>0
    def sign2(s,a): return s.sign1(s.conj(a))
def contin(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s   # [P1;..Pn] = p/r ; so [0;P]= r/p ; q = K(P1..P_{n-1}), s=K(P2..P_{n-1})
def ring_for(P,k):
    """y=[t;P,y], P palindrome. returns list of (t,n0) for first k valid t"""
    p,q,r,s=contin(P); assert q==r
    h,g,h2=p,q,s
    t0=(-h2*pow(g,-1,h))%h if h>1 else 0
    out=[]; j=0
    while len(out)<k:
        t=t0+j*h; j+=1
        if t<1: continue
        assert (t*g+h2)%h==0
        out.append((t,(t*g+h2)//h))
    return out
def cf_quad(t,n0,N):
    """CF of y=(t+sqrt D)/2 by exact integer algorithm: y=(P+sqrtD)/Q"""
    D=t*t+4*n0; Pq,Q=t,2; out=[]; sd=isqrt(D); assert sd*sd!=D
    for _ in range(N):
        a=(Pq+sd)//Q; out.append(a); Pq=a*Q-Pq; Q2=(D-Pq*Pq); assert Q2%Q==0; Q=Q2//Q
    return out
def issq(n): return n>=0 and isqrt(n)**2==n
def sqclass_same(Rg,a,b):
    """a,b tot pos in O=Z[y] (D squarefree, t odd => maximal). a*b square in K?  g=a*b; g = x^2 iff ...
    g=(A+B sqrtD)/2 square in K iff N(g)=m^2 rational square and (Tr(g)+2m)/... : x^2=g, x=(p+q sqrtD); 
    g square in K iff N(g)=m^2 and one of (Tr g +- 2m) is a square in Q or D*square (Tr g + 2m = (x+x')^2 or (x-x')^2...)"""
    g=Rg.mul(a,b); n=Rg.norm(g)
    if not issq(n): return False
    m=isqrt(n); T=Rg.tr(g)
    # x+x' rational with (x+x')^2 = T+2 N(x), N(x)=+-m
    for sg in (1,-1):
        v=T+2*sg*m
        if v>0 and issq(v): return True     # x+x' = sqrt(v) rational nonzero => x in K
        if v==0: # x'=-x => x^2 = g rational multiple.. g=-N(x) rational: g = D*q^2
            pass
    # fallback g rational
    if g[1]==0:
        return issq(g[0]) or (g[0]%Rg.D==0 and issq(g[0]//Rg.D)) or issq(g[0]*Rg.D)
    return False
