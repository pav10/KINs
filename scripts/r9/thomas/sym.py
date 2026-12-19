from sympy import symbols, expand, rem, Poly, resultant, factor, simplify
a,y=symbols('a y')
b=2*a+3
f=y*(y-a)*(y-b)-1
g=a*y**2-(3*a*a+3*a-1)*y+2*a**3+3*a*a-a-1
def tr_over_fprime(h):   # Euler: sum h(r)/f'(r) = coeff of y^2 in h mod f
    return expand(Poly(rem(expand(h), f, y), y).coeff_monomial(y**2))
phi=b-y; psi=y**2*phi
print('Tr(d0*rho), Tr(d0*rho*phi), Tr(d0*psi):', [tr_over_fprime(g*h) for h in (y, y*phi, psi)])
print('Res(f,g) =', factor(resultant(f,g,y)))
print('g(1) =', factor(expand(g.subs(y,1))), ' g(b) =', factor(expand(g.subs(y,b))), ' vertex =', (3*a*a+3*a-1)/(2*a))
# second functional delta' = h2/f' with Tr(d' rho x_cv) = a+4-v : solve
c0,c1,c2=symbols('c0 c1 c2'); h2=c2*y**2+c1*y+c0
from sympy import solve
sol=solve([tr_over_fprime(h2*y)-(a+4), tr_over_fprime(h2*y*phi)-0, tr_over_fprime(h2*psi)+1],[c0,c1,c2])
print('delta prime * f\' =', sol)
h2s=h2.subs(sol)
print('Res(f,h2) =', factor(resultant(f,h2s,y)), ' h2(1)=',factor(expand(h2s.subs(y,1))), ' h2(b)=', factor(expand(h2s.subs(y,b))))
# indecomposables box identity: Tinkova alpha_{v,w} = rho * x_{c,v}, w = a v + c
v,c=symbols('v c'); w=a*v+c
alpha=-v+(b*w+1)*y-w*y**2
print('alpha - rho*(1+phi*(c+v*rho)) mod f =', rem(expand(alpha - y*(1+phi*(c+v*y))), f, y))
# eta
print('Tr(eta*alpha) with eta=(y-a)/f\':', simplify(tr_over_fprime((y-a)*alpha)))
