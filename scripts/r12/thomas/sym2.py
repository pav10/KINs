import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Pencil F_lam = p + lam*q (functional (1,lam,0)): Gram on Z[rho] in basis (1,phi,theta); det = -f(lam)  => F_lam is
positive definite exactly for rho_1 < lam < rho_2 (f>0 there), signature of p (lam=0) is (2,1) on O, i.e. (4,2) on M.
Also: p-Gram of O, and rho*(0,mu,nu) = (nu,0,b nu-mu), u*(c,m,n) = (-m, b c + a b m - n, c + a m)."""
from sympy import symbols, expand, rem, Poly, Matrix, factor
a,y,L,mu,nu,c,m,n=symbols('a y lam mu nu c m n'); b=2*a+3; f=expand(y*(y-a)*(y-b)-1); phi=a-y; theta=y*(y-a); u=(y-a)*(y-b)
def cmn(h):
    p=Poly(rem(expand(h),f,y),y); c0,c1,c2=[p.coeff_monomial(s) for s in (1,y,y**2)]
    return [expand(c0+(c1+a*c2)*a), expand(-(c1+a*c2)), expand(c2)]
B=[1,phi,theta]
G=Matrix(3,3,lambda i,j: cmn(B[i]*B[j])[0]+L*cmn(B[i]*B[j])[1])
print('Gram(1,lam,0) =',G.tolist()); print('minors:',[factor(G[:k,:k].det()) for k in (1,2,3)])
print('det + f(lam) =',expand(G.det()+f.subs(y,L)))
print('p-Gram:',G.subs(L,0).tolist(),'det',G.subs(L,0).det())
print('rho*(mu phi+nu theta) =',cmn(y*(mu*phi+nu*theta)),'  u*(c+m phi+n theta) =',cmn(u*(c+m*phi+n*theta)))
print('f(a-1) =',expand(f.subs(y,a-1)),' f(a) =',expand(f.subs(y,a)),' f(1/(a b-1))*(ab-1)^3 =',factor(expand(f.subs(y,1/(a*b-1))*(a*b-1)**3)))
print('(1-phi)^2 =',cmn((1-phi)**2),' phi^2 =',cmn(phi**2),' rho*phi^2 =',cmn(y*phi**2))
