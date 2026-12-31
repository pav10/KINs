import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""R23/T3: genus of the curve C_F parametrising members a0 with det G_c * eps * det G_c' in K^2.
x = eps (eps = P mu0 + Q), sigma: x -> 1/x.  F(x) = det_c(x) * x * det_c'(x) (polynomial in x).
R = odd-order points of F on P^1 (incl. infinity iff deg F odd), R'' = R Delta sigma(R).
g(C_F) = |R|/2 + |R''|/4 - 2 (valid if R and R'' nonempty).  Same limit superset as scripts/r22/ternary/siegel.py."""
import sys, itertools, numpy as np, sympy as sp
sys.path.insert(0,(_R + '/scripts/r21/ternary')); sys.path.insert(0,(_R + '/scripts/r19/ternary'))
from pm2 import countA, countB, blocksplit, mats
from members import members
u1,u2,u3=map(int,sys.argv[1:4]); verbose=len(sys.argv)>4
P,Q,Q1,_=members((u1,u2,u3),2,0)
x=sp.symbols('x')
w=2+u2*u3; n=1+u1*u2; tol=1e-9
mu0=(x-Q)/sp.Integer(P); b1=1+u1*mu0; mu1=mu0+u2*b1
def cfv(l):
    v=float(l[-1])
    for t in reversed(l[:-1]): v=t+1/v
    return v
def detp(al,mu,Y):
    G=sp.Matrix(3,3,lambda i,j:(al if i==j else 0)+mu*Y[i][j])
    return sp.Poly(sp.expand(G.det()*P**3),x)
cfgs=[]
hiA=u1+1/cfv([u2,u3,u2,u1])
for X in mats(1,n,lambda X: True):
    if any((X[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
    Y=[[((n if i==j else 0)-X[i][j])//u2 for j in range(3)] for i in range(3)]
    ev=np.linalg.eigvalsh(np.array(Y,float))
    if ev.min()<-tol or ev.max()>hiA+tol: continue
    if countA(w,X)[0]<7: continue
    dA=detp(1,mu0,Y); spl=blocksplit(X) is not None
    cfgs.append(('A',X,spl,dA,Y))
    dC=sp.Poly(sp.expand(x**3*dA.as_expr().subs(x,1/x)),x)
    cfgs.append(('C',X,spl,dC,Y))
e=1/cfv([u2,u1])
for M in mats(1,w+u2,lambda M: True):
    if any((M[i][j]-(1 if i==j else 0))%u2 for i in range(3) for j in range(3)): continue
    Y=[[(M[i][j]-(1 if i==j else 0))//u2 for j in range(3)] for i in range(3)]
    ev=np.linalg.eigvalsh(np.array(Y,float))
    if ev.min()<-e-tol or ev.max()>u3+e+tol: continue
    if countB(w,M)[0]<7: continue
    cfgs.append(('B',M,blocksplit(M) is not None,detp(b1,mu1,Y),Y))
def oddpart(H):
    _,fl=sp.factor_list(H.as_expr(),x)
    O=sp.Poly(1,x)
    for f,m in fl:
        if m%2: O=O*sp.Poly(f,x)
    return O.degree()+(H.degree()%2), O
print("shape",(u1,u2,u3),"P,Q,Q1",P,Q,Q1,"configs",len(cfgs),"nonsplit",sum(1 for c in cfgs if not c[2]),flush=True)

from collections import Counter
T=sp.symbols('T')
def toT(W):
    # W Laurent poly in x, symmetric under x->1/x; return poly in T=x+1/x
    W=sp.expand(W); out=0
    while W!=0:
        k=sp.degree(sp.expand(W*x**50),x)-50
        c=sp.expand(W*x**50).as_poly(x).LC()
        out+=c*T**k; W=sp.expand(W-c*(x+1/x)**k)
    return out
def odddeg(H):
    if H==0: return -1
    _,fl=sp.factor_list(sp.expand(H),T)
    return sum(sp.degree(f,T) for f,m in fl if m%2==1)
def degenerate(F):
    """F with R = sigma R: write F = c x^e W(x) h^2, W symmetric -> Phi(T); return list of hyperelliptic RHS"""
    c,fl=sp.factor_list(F.as_expr(),x)
    O=sp.Integer(1); e=0
    for f,m in fl:
        if m%2==0: continue
        if sp.expand(f-x)==0: e^=1
        else: O*=f
    d=sp.degree(O,x)
    if d%2: O*=x; e^=1; d+=1
    W=sp.expand(O/x**(d//2)); e^=(d//2)%2
    if sp.expand(W-W.subs(x,1/x))!=0: return None
    Phi=sp.expand(c*toT(W))
    if e==0: return [Phi, sp.expand(Phi*(T**2-4))]
    return [sp.expand(Phi*(T+2)), sp.expand(Phi*(T-2))]
stat=Counter(); resid=[]
for i,c in enumerate(cfgs):
    for j,cp in enumerate(cfgs):
        if c[2] and cp[2]: continue
        F=c[3]*sp.Poly(x,x)*cp[3]
        d=F.degree()
        r,O=oddpart(F)
        Ft=sp.Poly(sp.expand(x**d*F.as_expr().subs(x,1/x)),x)
        H=sp.Poly(x**d,x)*F*Ft
        r2,_=oddpart(H)
        mpm=sum(1 for x0 in (1,-1) if (lambda k: k%2)(next(m for m in range(0,40) if F.as_expr().subs(x,x0)==0 and False) if False else sp.Poly(F.as_expr(),x).as_expr() and 0) )
        mm=0
        for x0 in (1,-1):
            k=0; G=F
            while G.eval(x0)==0: G=sp.Poly(sp.quo(G.as_expr(),x-x0),x); k+=1
            if k%2: mm+=1
        stat['m=%d'%mm]+=1
        if r>0 and r2>0:
            g=sp.Rational(r,2)+sp.Rational(r2,4)-2
            stat['gdoc=%s,m=%d'%(g if g<3 else '>=3',mm)]+=1
            if g>=1: stat['g>=1']+=1; continue
            stat['g<=0']+=1; resid.append((c[0],c[1],cp[0],cp[1],'genus',g)); continue
        if r==0: stat['F square']+=1; resid.append((c[0],c[1],cp[0],cp[1],'Fsquare')); continue
        hs=degenerate(F)
        if hs is None: stat['degen?']+=1; resid.append((c[0],c[1],cp[0],cp[1],'degen-unknown')); continue
        degs=[odddeg(h) for h in hs]
        bad=[h for h,dd in zip(hs,degs) if dd<=2]
        # odd part deg 0 with constant non-square/negative never square: check
        bad2=[]
        for h in bad:
            cst,fl=sp.factor_list(h,T)
            if odddeg(h)==0 and (cst<0 or not sp.sqrt(cst).is_rational): continue
            bad2.append(sp.factor(h))
        if not bad2: stat['degen finite']+=1; continue
        if all(sp.degree(h,T)==1 and sp.expand(h.subs(T,2)*h.subs(T,-2))==0 and sp.sqrt(sp.Poly(h,T).LC()).is_rational for h in bad2):
            stat['c*eps, c square: never']+=1; continue
        stat['degen residual']+=1; resid.append((c[0],c[1],'S' if c[2] else 'N',cp[0],cp[1],'S' if cp[2] else 'N','residual',bad2))
print("stat",dict(stat))
for t in resid: print("RESID",t)
