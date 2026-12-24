import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
from sympy import *
from q import R, sqclass_same, issq, cf_quad
from math import gcd
m,k,Y=symbols('m k Y')
u=5*m+5; t=u**2+1
def red(e): return rem(expand(e), Y**2-t*Y-u, Y)
x=4*m+5; y=m+1; a=2*m+1
X=Matrix([[x,a],[a,y]]); G=eye(2)+Y*X
eps=red(G.det()); print('det G =',factor(eps.coeff(Y,0)),'+',factor(eps.coeff(Y,1)),'Y')
print('N(eps)-1 =',red(eps*eps.subs(Y,t-Y))-1, '; (1+uY)^2-(u+1)eps =',red((1+u*Y)**2-(u+1)*eps))
print('Delta factor:',factor(expand(t**2+4*u)))
N1=expand(1+x*t-x*x*u); N2=expand(1+y*t-y*y*u)
print('N1=',factor(N1),' N2=',factor(N2))
print('tr X - (u+1) =',expand(x+y-u-1),' det X-(u-1) =',expand(x*y-a*a-(u-1)), ' det(X-uI)=',expand((X-u*eye(2)).det()))
# products of the two edge values
x1=1+x*Y; x2=1+y*Y
pr=red(x1*x2); print('x1*x2 =',factor(pr.coeff(Y,0)),'+',factor(pr.coeff(Y,1)),'Y')
print('N1*N2 =',factor(expand(N1*N2)))
# in k (m=2k+1)
for nm,f in (('u+1',u+1),('cubic',expand((t**2+4*u)/(u+1)).simplify()),('N1',N1),('N2',N2)):
    f=factor(expand(f.subs(m,2*k+1))); print(nm,'in k:',f)
