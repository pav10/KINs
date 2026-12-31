import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, sympy as sp
sys.path.insert(0,(_R + '/scripts/r21/ternary'))
from members import members
T,a,t=sp.symbols('T a t')
for sh in [(13,1,5),(14,1,5),(15,1,5),(16,1,5)]:
    u1,u2,u3=sh; P,Q,Q1,_=members(sh,2,0); n=1+u1*u2
    a0=(T/2-Q)/sp.Integer(P); c0=(2*a0*Q+Q1)/P
    for X,lam_x in [([[2,3,3],[3,5,5],[3,5,9]],2),([[2,3,2],[3,5,3],[2,3,12]],5)]:
        Y=sp.Matrix(3,3,lambda i,j:(n if i==j else 0)-X[i][j])
        cp=sp.factor(Y.charpoly(t).as_expr()); lam=n-lam_x
        Nf=lambda l: sp.expand(1+2*a0*l-c0*l**2)
        # gamma-pair check on the quadratic factor
        q=sp.quo(Y.charpoly(t).as_expr(),t-lam,t); r=sp.solve(q,t)
        g=lambda l:(-Q*l+P)/(-Q1*l+Q)
        gp=sp.simplify(g(r[0])-r[1])==0
        Phi=sp.factor(sp.expand(sp.prod([Nf(l) for l in r])))
        Tl=sp.solve(Nf(lam),T)[0]
        print(sh,"X-eig",lam_x,"lam",lam,"Y_ii match",lam in [Y[i,i] for i in range(3)],"0<lam<u1",0<lam<u1,
              "charpoly",cp,"gamma-pair",gp,"pairprod",Phi,"N(1+lam mu0)=",sp.factor(Nf(lam)),"T_lam",Tl,"T_lam=+-2?",Tl in (2,-2))
