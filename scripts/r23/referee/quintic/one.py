import sys, cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
from math import log
def Fib(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
m,t=map(int,sys.argv[1:3]); v,u=Fib(m),Fib(m-1); x=pari('x')
f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
g=pari.polrecip(f); D=pari.poldisc(g); fa=pari.factor(abs(D))
print('irred',pari.polisirreducible(f),'window',0.43*v<=t<=0.55*v, 'sturm',pari.polsturm(f))
dK=pari.nfdisc([g,fa]); idx=int(pari.sqrtint(D//dK)); print('idx',idx,pari.factor(idx),'v/38',v/38,'v^2/70',v*v/70)
lam=(1+5**.5)/2
K=max(k for k in range(40) if lam**(4*k)*3.6<=v*v)
Kp=max([k for k in range(K+1) if 70*idx*lam**(2*k)<=v*v],default=None)
print('K',K,"K'",Kp, 'Remark2 bound',int(log(v*v/(70*idx))/log(lam*lam)))
print('b3 b2 b1', v*v, -(u*u+v*t), u*u-u*t)
