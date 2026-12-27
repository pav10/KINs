"""Symbolic check of Lemma 2.1(c), 2.2 (rank 3, general v): with c u = 2a, mu, mu' roots of x^2 - 2a x - c."""
import sympy as sp
a,u,D,t=sp.symbols('a u D t',positive=True); v=sp.symbols('v1:4')
c=2*a/u; s=sp.sqrt(a**2+c); mu=a+s; mub=a-s
G=sp.eye(3)+mu*sp.Matrix(v)*sp.Matrix(v).T
uu=sum(x**2 for x in v)
det=sp.simplify(G.det().subs(uu,u)) 
print('det - (1+u mu) on v.v=u:', sp.simplify((G.det()-(1+mu*uu)).expand()))
print('N(eta):', sp.simplify(((1+u*mu)*(1+u*mub)).expand()))
print('eta(1+t mu\') - (1+(u-t)mu):', sp.simplify(((1+u*mu)*(1+t*mub)-(1+(u-t)*mu)).expand()))
for i in range(3):
    e=sp.Matrix([1 if k==i else 0 for k in range(3)]); x=e+v[i]*mub*sp.Matrix(v)
    q=(x.T*G*x)[0]
    r=sp.simplify(sp.expand(q-(1+v[i]**2*mub)).subs(v[2]**2, u-v[0]**2-v[1]**2))
    print('Q(e_i + v_i mu\' v) - (1 + v_i^2 mu\') =', sp.simplify(sp.expand(r)))
