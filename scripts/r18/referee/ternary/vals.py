from sympy import *
k,q,t=symbols('k q t')
a=k+q*(k**2+k*q+1)/2; c=k*q+1; D=expand(a**2+c); s=Symbol('s')
def red(e):
    e=expand(e); p=Poly(e,s); out=0
    for (m,),co in p.terms(): out+=co*(D**(m//2))*s**(m%2)
    return expand(out)
def div(x,y):  # x/y in Q(k,q)(s)
    yc=y.subs(s,-s); num=red(x*yc); den=red(y*yc); return red(num/den)
mu=a+s; mup=a-s; beta=1+(k+q)*mu; mu1=q*beta+mu; eps=red(beta+(k+q)*mu1); xq=red(1+q*mu)
# Q(e_i + lam*v_i*v) = (1+mu t) + 2 lam t xq + lam^2 t q xq  (G v = xq v, B(e_i,v)= xq v_i)
def Qcomb(alpha,lam):  # Q(alpha e_i + lam v_i v)
    return red(alpha**2*(1+mu*t) + 2*alpha*lam*t*xq + lam**2*t*q*xq)
lf=div(beta,red(eps*mup)); lg=div(k,mup); lh=-div(mu,red(eps*mup))
yt=red(beta+(k+t)*mu1)
chk=[("f",Qcomb(1,lf)-(1+t*mup)),("g",Qcomb(mu,lg)-yt),("h",Qcomb(mup,lh)-yt.subs(s,-s))]
for n,e in chk: print(n, simplify(red(e)))
# integrality: beta/eps, mu/eps in O (eps unit) and v/mu' pairings
print("Q(v/mu') = q x_q/mu'^2 - q eps:", simplify(red(div(q*xq,red(mup**2))-q*eps)))
print("x_q/mu' - eps mu':", simplify(red(div(xq,mup)-eps*mup)))
