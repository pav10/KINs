import sympy as sp
x,u,v,t=sp.symbols('x u v t')
B=v**2*x**3-(u**2+v*t)*x**2+(u**2-u*t)*x-1
f=sp.Poly(sp.expand((x**2-x-1)*B+x),x)
a=f.all_coeffs()  # a0..a5
print('a=',[sp.factor(c) for c in a])
def red(p):
    # reduce poly in x modulo f over Q(u,v,t)
    return sp.Poly(p,x).rem(f)
def cass(e):
    # reduce u-degree using u^2 = v^2-u*v-1
    e=sp.expand(e); 
    return sp.expand(sp.rem(sp.Poly(e,u),sp.Poly(u**2+u*v-v**2+1,u)).as_expr())
om=[sp.Integer(1)]+[sum(a[j]*x**(k-j) for j in range(k)) for k in range(1,5)]
zp=(u+v*x)*x
rows=[]
for w in om:
    r=red(sp.expand(zp*w))
    co=[sp.together(r.coeff_monomial(x**i)) for i in range(5)]
    rows.append(co)
for i,co in enumerate(rows):
    print('zeta psi omega_%d:'%i)
    for j,c in enumerate(co):
        n,d=sp.fraction(sp.factor(c))
        print('   x^%d: num=%s  den=%s'%(j,cass(n),d))
M=sp.Matrix([[sp.expand(c) for c in co] for co in rows])
dM=sp.factor(cass(sp.factor(M.det())))
print('det M =',dM)
Minv=M.inv()
targets={'1':[1,0,0,0,0],'psi':[0,1,0,0,0],'v psi^2':[0,0,v,0,0],'psi^2+v^2psi^3':[0,0,1,v**2,0]}
for name,T in targets.items():
    c=sp.Matrix([T])*Minv
    out=[]
    for e in c:
        n,d=sp.fraction(sp.factor(sp.together(e)))
        n=cass(n); d=cass(d)
        q=sp.factor(sp.cancel(n/d)) if True else None
        out.append((n,d))
    print(name,':')
    for n,d in out: print('    num',n,' | den',d)
