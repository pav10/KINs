import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, sympy as sp
sys.path.insert(0,(_R + '/scripts/r21/ternary'))
from members import members
for sh in [(14,1,5),(16,1,5),(18,1,7),(24,1,10),(9,2,8),(6,1,5),(3,4,4)]:
    u1,u2,u3=sh
    P,Q,Q1,mem=members(sh,2,0)
    s=sp.symbols('s'); k=sp.Rational(Q*Q-P*Q1,P*P)
    mu0=s-sp.Rational(Q,P)
    b1=1+u1*mu0; mu1=mu0+u2*b1; al2=b1+u3*mu1; mu2=mu1+u2*al2; eps=sp.expand(al2+u1*mu2)
    print(sh,"P,Q,Q1",P,Q,Q1,"kappa",k,"eps",sp.factor(eps), "N(eps)", sp.simplify(eps*eps.subs(s,k/s)))
