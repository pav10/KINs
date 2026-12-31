import sys
from fractions import Fraction as Fr
def Fib(n):
    if n<0: return (-1)**((-n)+1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
def ab(v,u,X,Y):
    a=v*v*X**3+u*u*X*X*Y+u*u*X*Y*Y+Y**3+X*Y**4
    b=X*Y*(v*X-u*Y)
    return a,b
for m in map(int,sys.argv[1:]):
    v,u=Fib(m),Fib(m-1); lam=(1+5**.5)/2
    K=0
    while lam**(4*(K+1))*3.6<=v*v: K+=1
    print('m',m,'K',K)
    for k in range(-K,K+1):
        if k==0: continue
        X,Y=Fib(2*k-1),Fib(2*k); a,b=ab(v,u,X,Y)
        print(k, '%.6f'%(-a/b/v))
