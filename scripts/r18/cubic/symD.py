import sympy as sp
u,v,j,x=sp.symbols('u v j x')
E=14*u**3+15*u**2*v+12*u+4*v
kap=13*u**3+16*u**2*v+12*u+4*v
q2=u**2*j; q1=(u+j*E)/v; q0=1-q2-q1
n=v*kap*j
f=n*(x**3-2*x**2+1)+q2*x**2+q1*x+q0
D=sp.discriminant(sp.Poly(sp.expand(f*v),x))  # disc of v*f = v^4 disc f
G=sp.Poly(v**2-u**2-u*v-1,v)
def red(e):
    p=sp.Poly(sp.expand(e),v); q,rem=sp.div(p,G); return sp.expand(rem.as_expr())
Dj=sp.Poly(sp.expand(D),j)
coeffs=[sp.factor(red(c)) for c in Dj.all_coeffs()]
for k,c in enumerate(coeffs): print('j^%d:'%(4-k),c)
