import sympy as sp
u,v,q2,q1,r=sp.symbols('u v q2 q1 r')
a2=-(2*r**3*u*v - 5*r**2*u*v + 3*r**2*v**2 + 4*r*u*v - 4*r*v**2 - u*v + 1)/((r - 1)**2*(r**2*v**2 + 2*r*u*v - u*v + v**2 - 1))
a1=r*(r**3*u*v - 6*r*u*v + 3*r*v**2 + 6*u*v - 4*v**2 + 2)/((r - 1)**2*(r**2*v**2 + 2*r*u*v - u*v + v**2 - 1))
rr=(u+2*v)/(2*v)
cas={}
def red(e):
    # reduce polynomial in u,v modulo v^2-u^2-u v-1 : replace v^2 -> u^2+u v+1 repeatedly
    e=sp.expand(e)
    p=sp.Poly(e,v)
    out=0
    G=sp.Poly(v**2-u**2-u*v-1,v)
    q,rem=sp.div(p,G)
    return sp.factor(sp.expand(rem.as_expr()))
A2=sp.together(a2.subs(r,rr)); A1=sp.together(a1.subs(r,rr))
n2,d2=sp.fraction(sp.factor(A2)); n1_,d1_=sp.fraction(sp.factor(A1))
print('q2(r) num',red(n2),' den',red(d2))
print('q1(r) num',red(n1_),' den',red(d1_))
