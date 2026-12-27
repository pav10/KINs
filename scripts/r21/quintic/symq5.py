# Symbolic proofs (mod Cassini u^2+uv-v^2+1) for R21/Q5: (*) for the family, J* = zeta psi R_F coordinates,
# z4-column in v^2 Z, det = v^5, and explicit integral combinations giving 1, psi, v psi^2, psi^2+v^2 psi^3.
import sympy as sp
x,u,v,t=sp.symbols('x u v t')
CAS=sp.Poly(u**2+u*v-v**2+1,u)
def cass(e): return sp.expand(sp.rem(sp.Poly(sp.expand(e),u),CAS).as_expr())
B=v**2*x**3-(u**2+v*t)*x**2+(u**2-u*t)*x-1
fx=sp.expand((x**2-x-1)*B+x); f=sp.Poly(fx,x)
F=sp.expand(v**5*fx.subs(x,-u/v))
print('F(-u,v) - v == 0 mod Cassini:', cass(F-v)==0)
a=f.all_coeffs()
print('b3 = v^2 (beta3 = v), f(0) = 1:', a[0]==v**2, a[5]==1)
om=[sp.Integer(1)]+[sum(a[j]*x**(k-j) for j in range(k)) for k in range(1,5)]
rows=[]
for w in om:
    r=sp.Poly(sp.expand((u+v*x)*x*w),x).rem(f)
    co=[sp.expand(r.coeff_monomial(x**i)) for i in range(5)]
    assert all(sp.denom(sp.together(c))==1 for c in co)
    rows.append([cass(c) for c in co])
M=sp.Matrix(rows)
print('entries polynomial in Z[u,v,t]: True;  z4 column:',[M[i,4] for i in range(5)])
print('det M == v^5 mod Cassini:', cass(M.det()-v**5)==0)
Minv=M.inv()
T={'1':[1,0,0,0,0],'psi':[0,1,0,0,0],'v psi^2':[0,0,v,0,0],'psi^2+v^2 psi^3':[0,0,1,v**2,0]}
for name,tv in T.items():
    c=[sp.cancel(cass(sp.numer(sp.together(e)))/cass(sp.denom(sp.together(e)))) for e in (sp.Matrix([tv])*Minv)]
    c=[sp.expand(e) for e in c]
    poly=all(sp.denom(sp.together(e))==1 for e in c)
    chk=[cass(sum(c[i]*M[i,j] for i in range(5))-tv[j]) for j in range(5)]
    print(name,': coefficients in Z[u,v,t]:',poly,' identity c.M == target mod Cassini:',all(e==0 for e in chk))
    print('    c =',c)
