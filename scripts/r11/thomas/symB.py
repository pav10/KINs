"""Symbolic check of Theorem B: 2*x_{m,n}*e_j = beta^2 + rho*beta''^2 for
a = k+k', g^2 = k k' - 1, m = a-(k-3)/2, j = k+2, n = (a+3)/2 + s*g (s=+-1), beta = 1+(j+s*g)*theta, beta'' = (2m-1)*phi."""
from sympy import *
k,kp,g,y=symbols('k kp g y')
a=k+kp; b=2*a+3
f=expand(y*(y-a)*(y-b)-1)
phi=a-y; theta=y*(y-a)
def red(h):
    h=rem(expand(h),f,y)
    h=expand(h)
    # reduce g^2 -> k*kp-1
    h=Poly(h,g)
    out=0
    for (e,),c in h.terms():
        out+=c*(k*kp-1)**(e//2)*g**(e%2)
    return expand(out)
m=a-(k-3)/Integer(2); j=k+2; h=(a+3)/Integer(2)
for s in (1,-1):
    n=h+s*g
    x=1+m*phi+n*theta; e=1+j*theta
    beta=1+(j+s*g)*theta; beta2=(2*m-1)*phi
    print('s',s,'identity residual:',red(2*x*e-beta**2-y*beta2**2))
    # the four values
    x2=red(x+2*e-2*beta); x3=red(x+2*e/y*1-2*beta2) if False else None
    u=expand((y-a)*(y-b))   # rho^-1
    X2=red(x+2*e-2*beta); X3=red(x+2*u*e-2*beta2); X4=red(x+2*e+2*u*e-2*beta-2*beta2)
    T2=1+m*phi+(a+3-n)*theta; T3=1+(m-2)*phi+(n+2)*theta; T4=1+(m-2)*phi+(a+5-n)*theta
    print('  x2-x_{m,a+3-n}:',red(X2-T2),' x3-x_{m-2,n+2}:',red(X3-T3),' x4-x_{m-2,a+5-n}:',red(X4-T4))
