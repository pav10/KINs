# Lemma U (docs/22b): Gram of (x,y) -> c(xy) and m(xy) on basis 1,phi,theta; and c(u z) = -m(z).  Symbolic in a (sympy).
import sympy as sp
a,y=sp.symbols('a y'); b=2*a+3
f=y**3-(a+b)*y**2+a*b*y-1
def red(e): return sp.rem(sp.expand(e),f,y)
phi=a-y; th=y*(y-a); B=[1,phi,th]
def cmn(e):
    e=sp.Poly(red(e),y); c0,c1,c2=[e.coeff_monomial(y**k) for k in range(3)]
    rr=c1+a*c2; return (sp.expand(c0+a*rr), sp.expand(-rr), sp.expand(c2))
Gc=sp.Matrix(3,3,lambda i,j: cmn(B[i]*B[j])[0]); Gm=sp.Matrix(3,3,lambda i,j: cmn(B[i]*B[j])[1])
print(Gc, sp.factor(Gc.det())); print(Gm, sp.factor(Gm.det()))
# u = rho^{-1}: rho*u = 1; u = (y^2-(a+b)y+ab)  since y(y^2-(a+b)y+ab)=1 mod f
u=y**2-(a+b)*y+a*b; assert red(y*u)==1
c,m,n=sp.symbols('c m n'); z=c+m*phi+n*th
print('c(u z) + m(z) =', sp.simplify(cmn(u*z)[0]+m))
