from fractions import Fraction as Fr
from scanr import Pr, fib
import math
for m in (9,15,21,27):
    v=fib(m); u=fib(m-1); w=u+v
    C={'(u+v)/(2u)':Fr(w,2*u),'(u+2v)/(2v)':Fr(u+2*v,2*v),'(2u+v)/(2u)': Fr(2*u+v,2*u), 'w^2/(2v^2)':Fr(w*w,2*v*v),
       '(w+v)/(2v)':Fr(w+v,2*v), 'v/(2u)+1/2': Fr(v,2*u)+Fr(1,2)}
    for k,r in C.items():
        p=Pr(r,u,v)
        if p is None: print(m,k,'deg'); continue
        d2=p[0]; d1=p[1]-Fr(u,v)
        print(m,k,float(r),'sigma=%.5g'%(float(d2/d1)), 'bits',math.lcm(d2.denominator,d1.denominator).bit_length(), 'v bits',v.bit_length())
