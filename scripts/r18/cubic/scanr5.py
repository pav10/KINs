import math, sys
from fractions import Fraction as Fr
from scanr import Pr, fib
import mpmath as mp
m=21; v=fib(m); u=fib(m-1)
r3=Fr(mp.nstr(mp.mpf('1.3090089216271519'),17))  # approx
# refine r3: double root location; just scan sigma around
for k in range(0,12):
    for s in (1,-1):
        r=Fr(13090089,10**7)+Fr(s,10**k)
        p=Pr(r,u,v); d2=p[0]; d1=p[1]-Fr(u,v)
        print(k,s,'%.4g %.4g sigma=%.4g'%(float(d2),float(d1),float(d2/d1)))
