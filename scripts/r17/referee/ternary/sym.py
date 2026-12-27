import sympy as sp
r=4
a,u,m,t=sp.symbols('a u m t')
v=sp.symbols('v1:%d'%(r+1))
c=2*a/u; n=2*a-m                  # mu' = 2a - mu
rel=sp.Poly(m**2-2*a*m-c, m)      # mu^2 = 2a mu + c  (mu mu' = -c)
def red(e):
    e=sp.together(sp.expand(e)); num,den=sp.fraction(e)
    num=sp.expand(num.subs(v[-1]**2, u-sum(x**2 for x in v[:-1])))
    num=sp.Poly(num,m).rem(sp.Poly(sp.expand(den*0+1)*(m**2-2*a*m-c)*u, m)) if False else num
    # reduce in m modulo m^2-2am-c
    q=sp.Poly(sp.expand(num*u),m)  # clear c's denominator
    R=sp.Poly(sp.expand((m**2-2*a*m)*u-2*a),m)
    rem=q.rem(R)
    out=sp.expand(rem.as_expr())
    out=sp.expand(out.subs(v[-1]**2, u-sum(x**2 for x in v[:-1])))
    return sp.simplify(out/den)
V=sp.Matrix(v); G=sp.eye(r)+m*V*V.T
print('det - (1+u mu):', red(G.det()-(1+m*u)))
print('N(eta) - 1:', sp.simplify(sp.expand((1+u*m)*(1+u*n)).subs(m**2,2*a*m+c)-1))
print('eta(1+t mu\') - (1+(u-t)mu):', sp.simplify(sp.expand((1+u*m)*(1+t*n)).subs(m**2,2*a*m+c)-(1+(u-t)*m)))
for i in range(r):
    x=sp.Matrix([1 if k==i else 0 for k in range(r)])+v[i]*n*V
    print(i, red((x.T*G*x)[0]-(1+v[i]**2*n)))
