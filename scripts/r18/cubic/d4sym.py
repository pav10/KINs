import sympy as sp
u,v,t,x,y=sp.symbols('u v t x y')
n=v**2*t; c=t+1
f=n*x**4-2*n*x**3+c*x**2+(n-c)*x-1
D=sp.discriminant(sp.Poly(f,x))
L=2*u+v
rhs=v**2*t*((v-1)**2*t+1)**2*((v+1)**2*t+1)**2*(L**2*t-20)
G=sp.Poly(v**2-u*v-u**2-1,v)
print('disc identity (needs Cassini only through L^2):', sp.div(sp.Poly(sp.expand(D-rhs),v),G)[1].is_zero)
F=n*x*(x-y)*(x**2-x*y-y**2)+y**2*(c*x**2-c*x*y-y**2)
print('F(-u,v)+v^2 = 0 mod Cassini:', sp.div(sp.Poly(sp.expand(F.subs({x:-u,y:v})+v**2),v),G)[1].is_zero)
z=sp.symbols('z'); g=n*z**2+(c-n)*z-1
print('f = g(x^2-x):', sp.expand(g.subs(z,x**2-x)-f)==0, ' disc g = A B:', sp.expand(sp.discriminant(g,z)-((v-1)**2*t+1)*((v+1)**2*t+1))==0)
