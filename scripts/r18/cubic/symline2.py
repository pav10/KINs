from fractions import Fraction as Fr
from scanr import Pr, fib
for m in (5,7,11,13,17,19,23,25):
    v=fib(m); u=fib(m-1); W=3*u+2*v
    r=Fr(u+2*v,2*v); p=Pr(r,u,v)
    d2=p[0]; d1=p[1]-Fr(u,v)
    print(m, d2*W*W, d1*W*W, d1*W*W*v, 'u,v',u,v)
