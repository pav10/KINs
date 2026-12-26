import sympy as sp
from line import setup, fibs
x,y,q2,q1,t=sp.symbols('x y q2 q1 t')
for m in (7,9,11):
    v,u,n1,F,Q=setup(m,q2,q1)
    f=F.subs(y,1)
    pts={}
    for rr in [0,2,-1,sp.Rational(1,2),3,-2,sp.Rational(3,2),sp.Rational(-1,2)]:
        sol=sp.solve([f.subs(x,rr),sp.diff(f,x).subs(x,rr)],[q2,q1],dict=True)
        if sol: pts[rr]=(sol[0][q2],sol[0][q1])
    Pinf=(0,sp.Rational(u,v))
    for rr,(a,b) in pts.items():
        # line Pinf + t*(P(r)-Pinf)
        L2=Pinf[0]+t*(a-Pinf[0]); L1=Pinf[1]+t*(b-Pinf[1])
        D=sp.discriminant(sp.Poly(f.subs({q2:L2,q1:L1}),x))
        print(m,rr,(a,b),sp.factor_list(sp.factor(D))[1].__len__(), [sp.degree(fa,t) for fa,e in sp.factor_list(D)[1]], [e for fa,e in sp.factor_list(D)[1]])
