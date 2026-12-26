import math, sys
from fractions import Fraction as Fr
from scanr import Pr, fib
m=int(sys.argv[1]) if len(sys.argv)>1 else 21
v=fib(m); u=fib(m-1)
res=[]
for den in range(1,60):
  for num in range(-3*den,3*den+1):
    if math.gcd(num,den)!=1: continue
    r=Fr(num,den)
    if r==1: continue
    p=Pr(r,u,v)
    if p is None: continue
    d2=p[0]; d1=p[1]-Fr(u,v)
    if d1==0: continue
    delta=d2/d1
    if -0.3<delta<10:
        L=math.lcm(d2.denominator,d1.denominator)
        res.append((den,float(r),float(delta),L.bit_length(), float(d1)))
for x in res[:40]: print(x)
print(len(res))
