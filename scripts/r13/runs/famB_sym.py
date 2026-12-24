import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Symbolic identities for Theorem A (family B: n=1, b=u-1, u=5m+5). All checks are polynomial identities
modulo mu^2 = t mu + u."""
from sympy import *
m,k=symbols('m k'); 
def red(e,mu,t,u):   # reduce poly in mu modulo mu^2 - t mu - u
    return rem(expand(e), mu**2-t*mu-u, mu)
mu=symbols('mu')
u=5*m+5; t=u**2+1
Dl=expand(t**2+4*u)
assert expand(Dl-(u+1)*(u**3-u**2+3*u+1))==0
x=4*m+5; y=m+1; a=2*m+1
assert expand(x+y-(u+1))==0 and expand(x*y-a*a-(u-1))==0
X=Matrix([[x,a],[a,y]]); I2=eye(2)
G=I2+mu*X
eps=(u**2-u+1)+u*(u**2-u+2)*mu
assert red(G.det()-eps,mu,t,u)==0                      # det G = eps
assert red((1+u*mu)**2-(u+1)*eps,mu,t,u)==0            # eps (u+1) = (1+u mu)^2
# norm of eps: eps*eps' with mu' = t - mu
epsc=eps.subs(mu,t-mu)
assert red(eps*epsc-1,mu,t,u)==0
# H = N(G) = I + tX - uX^2 = (X-uI)^2
H=I2+t*X-u*X*X
assert (H-(X-u*I2)**2).applyfunc(expand)==zeros(2)
assert expand((X-u*I2).det())==-1
# conjugate values: w_i = G^sigma (X-uI)^{-1} e_i, Q(w_i) = 1 + mu' X_ii
Gs=I2+(t-mu)*X; Wm=Gs*(X-u*I2).inv()
Qm=(Wm.T*G*Wm).applyfunc(lambda e: red(e,mu,t,u))
assert (Qm-(I2+(t-mu)*X)).applyfunc(expand)==zeros(2)
# eps-self-similarity: P^T adj(G) P = G with P=[[0,1],[-1,0]]
P=Matrix([[0,1],[-1,0]])
assert (P.T*G.adjugate()*P-G).applyfunc(expand)==zeros(2)
# CF: mu = [t; u, u-1, u, mu]
z=symbols('z'); cfv=t+1/(u+1/(u-1+1/(u+1/z)))
num=numer(together(cfv-z)); 
q,r=div(Poly(num,z),Poly(z**2-t*z-u,z)); assert r==0, r
print('CF identity ok, cofactor',factor(q.as_expr()))
N1=expand(1+x*t-x*x*u); N2=expand(1+y*t-y*y*u)
print('N1',factor(N1)); print('N2',factor(N2)); print('Delta',factor(Dl))
# m odd: m=2k+1
fs=[(u+1),(u**3-u**2+3*u+1),N1,N2]
fk=[expand(f.subs(m,2*k+1)) for f in fs]
for f in fk: print(factor_list(f))
Pk=prod(fk)
print('disc nonzero (squarefree poly):',discriminant(Pk,k)!=0, 'deg',degree(Pk,k))
for p in (2,3,5,7,11):
    ok=any(Pk.subs(k,kk)%(p*p)!=0 for kk in range(p*p)); print('p',p,'not fixed square divisor:',ok)
print('identities OK')
