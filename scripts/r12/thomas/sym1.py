import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Symbolic facts used in Theorem R (rank <= 4):
 (i) multiplication tables by rho, u = rho^-1 in the basis (1, phi, theta);
 (ii) positivity of the functionals l = (t0,t1,t2) (value on c+m phi+n theta = t0 c + t1 m + t2 n):
      l is totally positive  <=>  Gram matrix [l(b_i b_j)] positive definite (leading minors > 0)."""
from sympy import symbols, expand, rem, Poly, Matrix, factor, simplify
a,y=symbols('a y'); b=2*a+3; f=expand(y*(y-a)*(y-b)-1); phi=a-y; theta=y*(y-a); u=(y-a)*(y-b)
def cmn(h):
    p=Poly(rem(expand(h),f,y),y); c0,c1,c2=[p.coeff_monomial(s) for s in (1,y,y**2)]
    return [expand(c0+(c1+a*c2)*a), expand(-(c1+a*c2)), expand(c2)]
B=[1,phi,theta]
for nm,e in (('rho',y),('u',u),('phi',phi),('theta',theta)):
    print(nm,'* (1,phi,theta) =',[cmn(e*x) for x in B])
print('rho*u =',cmn(y*u))
s=symbols('s')
for nm,l in (('(1,1,0)',(1,1,0)),('(a,1,0)',(a,1,0)),('(1,a-1,0)',(1,a-1,0)),('(ab-1,1,0)',(a*b-1,1,0)),('(a-1,0,1)',(a-1,0,1))):
    G=Matrix(3,3,lambda i,j: sum(l[k]*cmn(B[i]*B[j])[k] for k in range(3)))
    mins=[expand(G[:k,:k].det()) for k in (1,2,3)]
    # shift a = 3+s: all coefficients >= 0 and constant > 0  => positive for a >= 3
    sh=[Poly(expand(m.subs(a,3+s)),s).all_coeffs() if m.has(a) else [m] for m in mins]
    print(nm,'minors',mins,' coefficients in s=a-3:',sh,' OK' if all(all(c>=0 for c in cs) and cs[-1]>0 for cs in sh) else ' CHECK')
