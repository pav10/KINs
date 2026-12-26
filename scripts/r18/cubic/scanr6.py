from fractions import Fraction as Fr
from scanr import Pr, fib
import sys
m=int(sys.argv[1]); v=fib(m); u=fib(m-1)
lo,hi=Fr(1309,1000),Fr(1310,1000)
N=4000
best=[]
for i in range(N+1):
    r=lo+(hi-lo)*i/N
    p=Pr(r,u,v); d2=p[0]; d1=p[1]-Fr(u,v)
    s=float(d2/d1) if d1 else 1e99
    best.append((abs(s),float(r),s,float(d1)))
best.sort()
for b in best[:8]: print(b)
