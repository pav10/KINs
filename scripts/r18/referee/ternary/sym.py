# independent symbolic check, using sympy sqrt(D) directly
from sympy import *
k,q,t,tp=symbols('k q t tp')
a=k+q*(k**2+k*q+1)/2; c=k*q+1; D=expand(a**2+c)
s=Symbol('s')  # s = sqrt(D), reduce s^2 -> D
def red(e):
    e=expand(e); p=Poly(e,s); out=0
    for (m,),co in p.terms(): out+= co*(D**(m//2))*s**(m%2)
    return expand(out)
mu=a+s; mup=a-s
print("factor D:",factor(D))
print("2aq - (c^2+cq^2-1) =",simplify(2*a*q-(c**2+c*q**2-1)))
beta=1+(k+q)*mu; mu1=q*beta+mu; eps=red(beta+(k+q)*mu1)
eA=eps.coeff(s,0); eB=eps.coeff(s,1)
print("N(eps)-1:", simplify(expand(eA**2-D*eB**2)-1))
xq=1+q*mu
print("eps mu'^2 - x_q:", simplify(red(eps*mup**2-xq)))
print("mu^2-beta-k mu1:",simplify(red(mu**2-beta-k*mu1)))
print("mu1 mu'^2 - (mu-k(kq+2)):",simplify(red(mu1*mup**2-(mu-k*(k*q+2)))))
print("mu-k+beta mu':",simplify(red(mu-k+beta*mup)))
yt=beta+(k+t)*mu1
print("y_t mu'^2 - (c^2-tk(kq+2)+t mu):",simplify(red(yt*mup**2-(c**2-t*k*(k*q+2)+t*mu))))
# CF check: alpha0 = sqrt D; partial quotients symbolic: verify the recursion with exact inequalities
# Use standard (P,Q) algorithm: x=(P+s)/Q
def nm(x):
    A=x.coeff(s,0);B=x.coeff(s,1);return expand(A**2-D*B**2)
# Norms
Xt=factor(nm(red(1+t*mu))); Yt=factor(nm(red(yt)))
print("X_t=",Xt); print("Y_t=",Yt)
print("Y_t - X_{q-t} =",simplify(Yt-Xt.subs(t,q-t)))
# is y_{q-t} = eps*sigma(x_t)?
sx=1+t*mup
print("y_{q-t} - eps sigma(x_t):",simplify(red(yt.subs(t,q-t)-eps*sx)))
