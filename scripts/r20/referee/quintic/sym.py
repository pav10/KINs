import sympy as sp
x,y,u,v,b3,b2,b1,be,e0,e1,X,c=sp.symbols('x y u v b3 b2 b1 beta3 e0 e1 X c')
Bh=b3*x**3+b2*x**2*y+b1*x*y**2-y**3
F=(x**2-x*y-y**2)*Bh+x*y**4
Fm=sp.expand(F.subs({x:-u,y:v}).subs(b3,v*be))
# impose Cassini v^2 = u v + u^2 + 1 : reduce mod relation
rel=v**2-u*v-u**2-1
star=-be*u**2+b2*u-b1*v-((u+v)-v**3)
r=sp.reduced(sp.expand(Fm-v - (-u*v)*star),[rel],v,u)[1]   # claim: F(-u,v)-v = -u v * star  mod rel ?
print('F(-u,v)-v + u v (*) mod Cassini:',sp.factor(r))
# integrality of 1/zeta: coefficients of F(1-uX, vX)
P=sp.Poly(sp.expand(F.subs({x:1-u*X,y:v*X}).subs(b3,v*be)),X)
print('coeffs/v integral polys:',[sp.simplify(cf/v).is_polynomial(u,v,be,b2,b1) and sp.Poly(sp.expand(cf/v),u,v,be,b2,b1).is_ground==False or sp.expand(cf/v) for cf in P.all_coeffs()][:1])
for i,cf in enumerate(P.all_coeffs()):
    q,rm=sp.div(sp.Poly(cf,v),sp.Poly(v,v)); print('deg',5-i,'remainder mod v:',rm.as_expr())
print('top coeff == F(-u,v):',sp.expand(P.all_coeffs()[0]-Fm)==0)
print('f(0)=',sp.expand(F.subs({x:0,y:1})))
# Q(X^k e1)=gamma p_k
g,p=sp.symbols('gamma psi'); Xm=sp.Matrix([[0,1],[1,1]]); G=g*(sp.eye(2)+p*Xm)
fib=lambda n: sp.fibonacci(n) if n>=0 else (-1)**(n+1)*sp.fibonacci(-n)
ok=all(sp.expand(((Xm**k*sp.Matrix([1,0])).T*G*(Xm**k*sp.Matrix([1,0])))[0]-g*(fib(2*k-1)+fib(2*k)*p))==0 for k in range(0,8))
Xi=Xm.inv(); ok2=all(sp.expand(((Xi**k*sp.Matrix([1,0])).T*G*(Xi**k*sp.Matrix([1,0])))[0]-g*(fib(-2*k-1)+fib(-2*k)*p))==0 for k in range(1,8))
print('Q(X^k e1)=gamma p_k, k=-7..7:',ok,ok2, ' det G:',sp.factor(G.det()))
# Lemma 2: general E = e1 x + e0
B0=sp.symbols('B0'); Bg=b3*x**3+b2*x**2*y+b1*x*y**2+B0*y**3
Fg=(x**2-x*y-y**2)*Bg+y**4*(e1*x+e0*y)
f0=Fg.subs({x:0,y:1})
d=sp.expand(Fg.subs({x:-u,y:v})-v*f0)
# substitute v^2=1+uv+u^2 repeatedly then check divisible by u
r=sp.reduced(d,[rel],v,u)[1]; print('Lemma2: (F(-u,v)-v f0) mod (Cassini,u):', sp.expand(r).subs(u,0))
