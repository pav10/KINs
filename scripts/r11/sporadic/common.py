import sys, os
R=__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..")+"/"
sys.path.insert(0,R+'/src'); sys.path.insert(0,R+'/scripts/r9/kappa'); sys.path.insert(0,R+'/scripts/r10/sporadic')
from fractions import Fraction as F
from math import lcm, isqrt
from rqf import QF
from gram import omega
from complete import FieldData
from indec import indecomposables
from lattice import exact_sq_classes, hnf
from sympy import factorint
def field(A,q,n):
    assert (q*q-1)%A==0
    B=(q*q-1)//A; c0=A*q**(2*n)-B; disc=c0*c0-4*q**(2*n)
    if disc%4==0: D=disc//4; ok = D%4 in (2,3)
    else: D=disc; ok = D%4==1
    from collections import Counter
    cnt=Counter()
    for f in (A*q**n-q-1,A*q**n-q+1,A*q**n+q-1,A*q**n+q+1):
        for p,e in factorint(f).items(): cnt[p]+=e
    for p,e in factorint(A).items(): cnt[p]-=2*e
    if disc!=D: cnt[2]-=2
    P=1
    for p,e in cnt.items(): P*=p**e
    assert P==D
    ok = ok and all(e<=1 for e in cnt.values())
    return B,c0,disc,D,ok
def elems(A,q,n,D,disc):
    B=(q*q-1)//A; c0=A*q**(2*n)-B; T=A*c0-2
    f = 1 if disc==D else 2   # sqrt(disc)=f*sqrt(D)
    g=QF(D,F(T,2),F(A*f,2)); v1=QF(D,F(c0,2),F(f,2))
    gc=g.conj(); eta=v1
    for _ in range(n): eta=eta/gc
    return g,gc,eta,v1
def pw(x,k):
    r=QF(x.D,1)
    for _ in range(k): r=r*x
    return r
class E:  # elements x+y*sqrt(-d) of K(sqrt -d)
    def __init__(s,d,x,y): s.d=d; s.x=x; s.y=y
    def __mul__(s,o): return E(s.d, s.x*o.x-s.d*s.y*o.y, s.x*o.y+s.y*o.x)
    def N(s): return s.x*s.x+s.d*s.y*s.y
def lattice_classes(D,d,a,gens):
    """M = sum O*gens in K(sqrt -d), form N(z)/a.  returns (#classes, per_edge, integral?)"""
    one=QF(D,1); w=omega(D); z=QF(D,0)
    G=[[one/a,z],[z,d/a]]
    vecs=[]
    for g in gens: vecs+= [(g.x,g.y),(w*g.x,w*g.y)]
    rows=[[v[0].a,v[0].b,v[1].a,v[1].b] for v in vecs]
    den=lcm(*[F(c).denominator for r in rows for c in r])
    H=[h for h in hnf([[int(F(c)*den) for c in r] for r in rows]) if any(h)]
    assert len(H)==4
    basis=[(QF(D,F(h[0],den),F(h[1],den)),QF(D,F(h[2],den),F(h[3],den))) for h in H]
    def Bf(u,v): return (u[0]*v[0]+d*u[1]*v[1])/a
    def inO(x):
        if D%4==1: return (2*x.a).denominator==1 and (2*x.b).denominator==1 and (2*x.a-2*x.b)%2==0
        return x.a.denominator==1 and x.b.denominator==1
    integral=all(inO(Bf(u,v)) for u in basis for v in basis)
    cl,pe=exact_sq_classes(D,G,basis)
    # determinant of M: det of Gram / index^2 -> report norm of volume via trace-lattice? skip
    return len(cl),pe,integral,cl
