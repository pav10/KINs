"""Independent G2 check at a concrete large t: elements a+b*y of Z[y], y^2 = t y + n0.
Sail found by brute force (indecomposability test), edges by consecutive differences; frames enumerated by exact PD test."""
import sys
from math import isqrt, gcd
from fractions import Fraction as F

def setup(P, k):
    # convergent matrix
    A=[[1,0],[0,1]]
    for p in P: A=[[A[0][0]*p+A[0][1],A[0][0]],[A[1][0]*p+A[1][1],A[1][0]]]
    h,g,h2=A[0][0],A[0][1],A[1][1]
    # admissible: h | t g + h2
    t0=next(t for t in range(h) if (t*g+h2)%h==0)
    t=t0+k*h; n0=(t*g+h2)//h
    return t,n0

def fl_sqrt_mul(x,Dp):  # floor(x*sqrt(Dp))
    if x>=0: return isqrt(x*x*Dp)
    return -isqrt(x*x*Dp)-1

class Fld:
    def __init__(s,t,n0):
        s.t=t; s.n0=n0; s.Dp=t*t+4*n0
        r=isqrt(s.Dp); assert r*r!=s.Dp
    def pos(s,a,b):  # a + b y >> 0 ; y,y' = (t +- sqrtDp)/2 : 2a+bt +- b sqrtDp > 0
        u=2*a+b*s.t
        # u + b r > 0 and u - b r > 0  <=> u > |b| r
        if u<=0: return False
        return u*u > b*b*s.Dp
    def emb(s,a,b):
        r=s.Dp**0.5; return (a+b*(s.t+r)/2, a+b*(s.t-r)/2)
    def mul(s,x,y_):
        a,b=x; c,d=y_
        # (a+by)(c+dy) = ac + (ad+bc) y + bd (t y + n0)
        return (a*c+b*d*s.n0, a*d+b*c+b*d*s.t)

def a_lower(K,b):  # minimal integer a with a + b y >>0 : a > -b y and a > -b y'
    # need 2a > -bt + |b| sqrtDp
    v=-b*K.t + isqrt(b*b*K.Dp)  # floor(-bt+|b|r)  (irrational -> strict)
    return v//2+1

def indecomposable(K,a,b):
    e1,e2=K.emb(a,b)
    w=(K.Dp)**0.5
    lo=int(-e2/w)-2; hi=int(e1/w)+2
    for b1 in range(lo,hi+1):
        a1=a_lower(K,b1)
        # need (a-a1)+(b-b1)y >>0 for some a1' >= a1: best is smallest a1
        if K.pos(a-a1,b-b1): return False
    return True

def left_sail(K, bmax):
    pts=[]
    for b in range(0,bmax+1):
        a0=a_lower(K,b)
        # indecomposables with this b: scan a from a0 upward a little
        for a in range(a0,a0+3*K.t+5):
            if indecomposable(K,a,b): pts.append((a,b))
            else:
                # once decomposable with larger a stays decomposable (add 1)
                if a>a0: break
    return pts

def main(P,k,R=12,U=8):
    t,n0=setup(P,k); K=Fld(t,n0)
    # need enough b: left points have q-coordinate <= h-ish; take bmax from conv
    A=[[1,0],[0,1]]
    for p in P: A=[[A[0][0]*p+A[0][1],A[0][0]],[A[1][0]*p+A[1][1],A[1][0]]]
    h,g=A[0][0],A[0][1]
    pts=left_sail(K,h)   # includes unit-edge start etc
    pts=[p for p in pts if p[0]>0 or p[1]>0]
    # sort along sail by ratio emb1/emb2
    pts.sort(key=lambda p: K.emb(*p)[0]/K.emb(*p)[1])
    assert pts[0]==(1,0), pts[:3]
    # walk: differences; stop at first difference == eps0=(g,h)
    edges=[]; i=0
    while i<len(pts)-1:
        d=(pts[i+1][0]-pts[i][0],pts[i+1][1]-pts[i][1])
        if d==(g,h): break
        j=i
        while j<len(pts)-1 and (pts[j+1][0]-pts[j][0],pts[j+1][1]-pts[j][1])==d: j+=1
        edges.append((pts[i],d,j-i)); i=j
    Lpts=set()
    for al,mu,u in edges:
        for x in range(u+1): Lpts.add((al[0]+x*mu[0],al[1]+x*mu[1]))
    best=(0,None)
    res=[]
    for jj,(al,mu,u) in enumerate(edges):
        for x1 in range(-R,R+1):
            for x2 in range(x1,R+1):
                for a in range(0,R+1):
                    if a==0 and x1==x2: continue
                    G11=(al[0]+x1*mu[0],al[1]+x1*mu[1]); G12=(a*mu[0],a*mu[1]); G22=(al[0]+x2*mu[0],al[1]+x2*mu[1])
                    if not K.pos(*G11): continue
                    d1=K.mul(G11,G22); d2=K.mul(G12,G12); det=(d1[0]-d2[0],d1[1]-d2[1])
                    if not K.pos(*det): continue
                    vals=set()
                    for u1 in range(0,U+1):
                        for u2 in range(-U,U+1):
                            if u1==0 and u2<=0: continue
                            n=u1*u1+u2*u2; m=x1*u1*u1+2*a*u1*u2+x2*u2*u2
                            v=(n*al[0]+m*mu[0], n*al[1]+m*mu[1])
                            if v in Lpts: vals.add(v)
                    res.append((len(vals),jj,(x1,a,x2)))
                    if len(vals)>best[0]: best=(len(vals),jj,(x1,a,x2))
    res.sort(reverse=True)
    print('P',P,'t',t,'edges',[(e[0],e[1],e[2]) for e in edges],'c?',len(edges),'best',best,'top',res[:5])

if __name__=='__main__':
    P=eval(sys.argv[1]); k=int(sys.argv[2])
    main(P,k,int(sys.argv[3]) if len(sys.argv)>3 else 12)
