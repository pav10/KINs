import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Per-shape gluing test (s = 6, D = 2,3 mod 4 fixed-shape family sqrt D = [a0; u1,u2,u3,u2,u1,2a0]).
Enumerate the CLOSED LIMIT-MODEL superset of window configurations with >= 7 pencil points (case A: E0 frame,
case B: E1 frame, case C = tau(A): E2 frame).  For every ordered pair (c, c') not both split, the gluing condition
det G_c = eps det G_c' mod K^x2 forces f := det G_c * eps * det G_c' in K^2.  We test the necessary conditions
 (i)  N(f)(a0) in Q^2,   and if N(f) = h^2 identically, (ii) (A +- h)/2 in Q^2  (f = A + B sqrt D),
as polynomials in a0: if the odd-multiplicity part has degree >= 3, Siegel => finitely many a0.  Prints pairs not
excluded this way."""
import sys, itertools, numpy as np, sympy as sp
sys.path.insert(0,(_R + '/scripts/r21/ternary')); sys.path.insert(0,(_R + '/scripts/r19/ternary'))
from pm2 import countA, countB, blocksplit, mats
from members import members
u1,u2,u3=map(int,sys.argv[1:4])
Pc,Qc,Q1c,_=members((u1,u2,u3),2,0)
a=sp.symbols('a'); Dp=sp.expand(a**2+sp.Rational(2*Qc,Pc)*a+sp.Rational(Q1c,Pc))
def mul(x,y): return (sp.expand(x[0]*y[0]+x[1]*y[1]*Dp), sp.expand(x[0]*y[1]+x[1]*y[0]))
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def sc(c,x): return (c*x[0],c*x[1])
def sig(x): return (x[0],-x[1])
one=(sp.Integer(1),sp.Integer(0)); zero=(sp.Integer(0),sp.Integer(0))
mu0=(a,sp.Integer(1)); al0=one
b1=add(one,sc(u1,mu0)); mu1=add(mu0,sc(u2,b1)); al2=add(b1,sc(u3,mu1)); mu2=add(mu1,sc(u2,al2)); eps=add(al2,sc(u1,mu2))
assert sp.expand(mul(eps,sig(eps))[0])==1, mul(eps,sig(eps))
def det3(G):
    t=zero
    for p in itertools.permutations(range(3)):
        sgn=sp.combinatorics.Permutation(list(p)).signature()
        x=one
        for i in range(3): x=mul(x,G[i][p[i]])
        t=add(t,sc(sgn,x))
    return t
def cfv(l):
    x=float(l[-1])
    for t in reversed(l[:-1]): x=t+1/x
    return x
w=2+u2*u3; n=1+u1*u2; tol=1e-9
cfgs=[]
hiA=u1+1/cfv([u2,u3,u2,u1])
for X in mats(1,n,lambda X: True):
    if any((X[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
    Y=[[((n if i==j else 0)-X[i][j])//u2 for j in range(3)] for i in range(3)]
    ev=np.linalg.eigvalsh(np.array(Y,float))
    if ev.min()<-tol or ev.max()>hiA+tol: continue
    if countA(w,X)[0]<7: continue
    G=[[add(al0 if i==j else zero, sc(Y[i][j],mu0)) for j in range(3)] for i in range(3)]
    sp_=blocksplit(X) is not None
    cfgs.append(('A',X,sp_,det3(G)))
    dC=mul(mul(eps,mul(eps,eps)),sig(cfgs[-1][3]))      # det(eps*sigma(G)) = eps^3 sigma(det G)
    cfgs.append(('C',X,sp_,dC))
e=1/cfv([u2,u1])
for M in mats(1,w+u2,lambda M: True):
    if any((M[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
    Y=[[(M[i][j]-(1 if i==j else 0))//u2 for j in range(3)] for i in range(3)]
    ev=np.linalg.eigvalsh(np.array(Y,float))
    if ev.min()<-e-tol or ev.max()>u3+e+tol: continue
    if countB(w,M)[0]<7: continue
    G=[[add(b1 if i==j else zero, sc(Y[i][j],mu1)) for j in range(3)] for i in range(3)]
    cfgs.append(('B',M,blocksplit(M) is not None,det3(G)))
print("shape",(u1,u2,u3),"P,Q,Q1",Pc,Qc,Q1c,"configs >=7 (limit superset):",len(cfgs),
      "nonsplit:",sum(1 for c in cfgs if not c[2]),flush=True)
def oddpart_deg(p):
    p=sp.Poly(sp.expand(p),a)
    if p.is_zero: return -1
    _,fl=sp.factor_list(p.as_expr(),a)
    return sum(sp.degree(f,a) for f,m in fl if m%2==1)
bad=0; npairs=0
for c in cfgs:
    for cp in cfgs:
        if c[2] and cp[2]: continue
        npairs+=1
        f=mul(mul(c[3],eps),cp[3])
        Nf=sp.expand(f[0]**2-f[1]**2*Dp)
        d=oddpart_deg(Nf)
        if d>=3: continue
        if d==0:   # N(f) = const * square; check constant square & then (A+-h)/2
            _,fl=sp.factor_list(Nf,a); c0=sp.factor_list(Nf,a)[0]
            h=sp.sqrt(c0)*sp.prod([f_**(m//2) for f_,m in fl])
            if h.is_rational is False or not sp.sqrt(c0).is_rational:
                continue   # N(f) = c*g^2 with c not a rational square: never a square (unless g(a0)=0)
            ok=True
            for sgn in (1,-1):
                dd=oddpart_deg(sp.expand((f[0]+sgn*h)/2))
                if dd<3 and dd!=-1: ok=False
                if dd==0:
                    cst=sp.factor_list(sp.expand((f[0]+sgn*h)/2),a)[0]
                    if cst<0 or not sp.sqrt(cst).is_rational: ok=True if ok else ok
            if ok: continue
        bad+=1
        print("NOT EXCLUDED",c[0],c[1],'S' if c[2] else 'N',"|",cp[0],cp[1],'S' if cp[2] else 'N',"oddpart deg",d,flush=True)
print("pairs tested",npairs,"not excluded",bad)
