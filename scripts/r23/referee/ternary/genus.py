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
stat=Counter(); low=[]
for c in cfgs:
    for cp in cfgs:
        if c[2] and cp[2]: continue
        F=c[3]*sp.Poly(x,x)*cp[3]
        d=F.degree()
        r,O=oddpart(F)
        Ft=sp.Poly(sp.expand(x**d*F.as_expr().subs(x,1/x)),x)
        H=sp.Poly(x**d,x)*F*Ft
        r2,_=oddpart(H)
        if r==0 or r2==0: g='deg'
        else: g=sp.Rational(r,2)+sp.Rational(r2,4)-2
        stat[g]+=1
        if g=='deg' or g<1:
            low.append((c[0],c[1],c[2],cp[0],cp[1],cp[2],r,r2,g,sp.factor(F.as_expr())))
print("genus distribution",dict(stat))
for t in low: print("LOW",t)
