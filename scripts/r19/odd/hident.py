"""Symbolic checks for Theorem H (sympy, exact).
(I1) eps0*sigma(y - r) = -(h r + g)(y - r*),  r* = -(h2 + g r)/(h r + g)   [y^2 = t y + n0, n0 = (t g + h2)/h, h h2 - g^2 = 1]
(I2) (r + x0)(r* + x0) = -1/h^2, so r < -x0  <=>  r* > -x0
(I3) N(y - r) = (r^2 - h2/h) - t (r + x0) = -(r + x0)(t - tau(r)) ; tau(r) = tau(r*)
"""
import sympy as sp
h,g,r,t,Y=sp.symbols('h g r t Y')
h2=(1+g**2)/h; n0=(t*g+h2)/h; x0=g/h
# represent elements a + b*y as pairs; multiply mod y^2 = t y + n0
def mul(u,v):
    a,b=u; c,d=v
    return (sp.simplify(a*c+b*d*n0), sp.simplify(a*d+b*c+b*d*t))
eps0=(g,h); sig=lambda u:(sp.simplify(u[0]+u[1]*t),sp.simplify(-u[1]))   # sigma(y)=t-y
rs=-(h2+g*r)/(h*r+g)
lhs=mul(eps0,sig((-r,1)))
rhs=(sp.simplify(-(h*r+g)*(-rs)), sp.simplify(-(h*r+g)))
print('I1', sp.simplify(lhs[0]-rhs[0])==0, sp.simplify(lhs[1]-rhs[1])==0)
print('I2', sp.simplify((r+x0)*(rs+x0)+1/h**2)==0)
N=lambda u: sp.expand(sp.simplify(u[0]**2+u[0]*u[1]*t-u[1]**2*n0))   # norm of a+b y (y y' = -n0, y+y' = t)
tau=lambda z:(z**2-h2/h)/(z+x0)
print('I3', sp.simplify(N((-r,1))-((r**2-h2/h)-t*(r+x0)))==0, sp.simplify(tau(r)-tau(rs))==0)
# (I4) for a quadratic d(y)=A y^2+B y+C with roots r1,r2: sigma(d) * eta = d*(y) := A* (y-r1*)(y-r2*), A* = h^2 d(-x0)
A,B,C=sp.symbols('A B C')
r1,r2=sp.symbols('r1 r2')
# check via generic roots: d = A (y-r1)(y-r2)
d=mul((-r1*A,A),(-r2,1))
eta=mul(eps0,eps0)
lhs=mul(eta,sig(d))
r1s=rs.subs(r,r1); r2s=rs.subs(r,r2)
Astar=h**2*A*(-x0-r1)*(-x0-r2)
rhs=mul((-r1s*Astar,Astar),(-r2s,1))
print('I4', sp.simplify(lhs[0]-rhs[0])==0, sp.simplify(lhs[1]-rhs[1])==0)
