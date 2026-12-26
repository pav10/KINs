import sympy as sp
a,mu,nu,r=sp.symbols('a mu nu r'); b=2*a+3
f=r*(r-a)*(r-b)-1
phi=a-r; th=r*(r-a)
def coords(e):
    e=sp.Poly(sp.rem(sp.expand(e),f,r),r)
    c0,c1,c2=[e.coeff_monomial(r**k) for k in range(3)]
    n=c2; rr=c1+a*c2
    return [sp.expand(c0+a*rr), sp.expand(-rr), sp.expand(n)]
de=mu*phi+nu*th
Y1=(a+b)*nu-mu; y0=r*(Y1-nu*r)
cz=coords(de*y0**2); czd=coords(de*y0)
N=sp.expand(mu*(mu-a*nu)*(b*nu-mu)+nu**3)
print('p(zeta,d)=',czd[0],' p(zeta)-N =',sp.expand(cz[0]-N))
print('nu r(zeta) - r(zeta,d)^2 - (mu - a nu) N =',sp.expand(nu*cz[2]-czd[2]**2-(mu-a*nu)*N))
b1,b2=sp.symbols('b1 b2')
be=b1*phi+b2*th
print('p(z,zeta) - (nu b1 - mu b2) =', sp.expand(coords(be*y0)[0]-(nu*b1-mu*b2)))
