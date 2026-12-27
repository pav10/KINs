# symbolic checks of Q1/Q4 identities, using Cassini u^2+uv-v^2=-1 (u eliminated via rational parametrisation check numerically for many m)
import sympy as sp
x,y,t,v,u,F,s,X=sp.symbols('x y t v u F s X')
c=t+1; n=v**2*t
Fxy=n*x*(x-y)*(x**2-x*y-y**2)+y**2*(c*x**2-c*x*y-y**2)
f=sp.expand(Fxy.subs(y,1))
print('f =',sp.Poly(f,x).all_coeffs())
A=(v-1)**2*t+1; B=(v+1)**2*t+1
g=n*X**2+(c-n)*X-1
print('disc g - AB =',sp.expand(sp.discriminant(g,X)-A*B))
# disc f in terms of u,v,t; reduce with Cassini numerically over Fibonacci m
D=sp.discriminant(f,x)
Lm2=5*v**2-4; C=Lm2*t-20
print('disc f / (v^2 t A^2 B^2 C) =',sp.factor(sp.simplify(D/(v**2*t*A**2*B**2*C))))
# Q4: N_{k/Q}(w) with w=1+F^2(1-z), z roots of g
zp,zm=sp.symbols('zp zm')
a_=1+F**2; b_=-F**2
Nw=sp.expand(a_**2+a_*b_*(n-c)/n+b_**2*(-1/n))
M=t*(1+F**2)*(v**2+F**2)+F**2
print('N(w)-M/n =',sp.simplify(Nw-M/n))
print('N(1+4z)-C/n =',sp.simplify(1+4*(n-c)/n+16*(-1/n)-C/n))
# h(s)=h(s') iff (s-s')(v^2-ss')=0
s2=sp.symbols('s2'); h=lambda q: q/((1+q)*(v**2+q))
print('h identity:',sp.factor(sp.together(h(s)-h(s2)).as_numer_denom()[0]))
# norm formula p_k: X=-a, Y=b with a=F_{2k-1}, b=F_{2k}; impose q=a(a+b)=1+b^2, a^2+ab-b^2=1 (Cassini) -> check F(-a,b)=M symbolically modulo these
a,b=sp.symbols('a b')
val=sp.expand(Fxy.subs({x:-a,y:b}))
# reduce: a^2 = 1 - a b + b^2
red=sp.rem(sp.Poly(val,a),sp.Poly(a**2+a*b-b**2-1,a))
print('F(-a,b) - M (mod Cassini) =',sp.expand(red.as_expr()-M.subs(F,b)))
