# a_k, b_k with F_k(t) = F(-X,Y) = -(a_k + t b_k); checks b_k != 0 (k != 0), Delta_kl != 0, gcd(a_l,b_l), |a_l| vs v^2
import sys, math
from fractions import Fraction
def Fib(n):
    if n<0: return (-1)**((-n)+1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
def Fval(v,u,t,x,y):  # F(x,y)=y^5 f(x/y), f=(x^2-x-1)(v^2x^3-(u^2+vt)x^2+(u^2-ut)x-1)+x
    return (x*x-x*y-y*y)*(v*v*x**3-(u*u+v*t)*x*x*y+(u*u-u*t)*x*y*y-y**3)+x*y**4
for m in map(int,sys.argv[1:]):
    v,u=Fib(m),Fib(m-1); lam=(1+5**.5)/2
    K=0
    while lam**(4*(K+1))*3.6<=v*v: K+=1
    ab={}
    for k in range(-K,K+1):
        X,Y=Fib(2*k-1),Fib(2*k)
        F0,F1=Fval(v,u,0,-X,Y),Fval(v,u,1,-X,Y)
        a,b=-F0,-(F1-F0)
        assert b==X*Y*(v*X-u*Y) or b==-X*Y*(v*X-u*Y), (k,b)
        ab[k]=(a,b)
    bz=[k for k in ab if ab[k][1]==0]
    D=[(k,l) for k in ab for l in ab if k<l and ab[k][0]*ab[l][1]-ab[l][0]*ab[k][1]==0]
    g=max(math.gcd(*ab[k]) for k in ab if k)
    mina=min(abs(ab[k][0]) for k in ab if k)
    print(m,'K',K,'b=0 at',bz,'Delta=0 pairs',D,'max gcd(a,b)',g,'min|a_k|/v^2 %.3g'%(mina/v**2),
          'max log_v|Delta| %.2f'%max(math.log(abs(ab[k][0]*ab[l][1]-ab[l][0]*ab[k][1]))/math.log(v) for k in ab for l in ab if k<l))
