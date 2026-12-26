import math
from fractions import Fraction as Fr
from scanr import Pr, fib, lam, lamp
m=21; v=fib(m); u=fib(m-1)
def good(d2,d1,base_n=0):
    al=float(d2); be=float(d2+d1)
    Ql=(lam-1)*(al*lam+be); Qlp=(lamp-1)*(al*lamp+be)
    nd=float(v*(d1*v+d2*(v-u)))
    return Ql,Qlp,nd
r0=Fr(-u,v)
for k in [1,2,3,4,5,6]:
  for s in (1,-1):
    r=r0+Fr(s,v**k)
    p=Pr(r,u,v)
    d2=p[0]; d1=p[1]-Fr(u,v)
    Ql,Qlp,nd=good(d2,d1)
    print(k,s,'Q(lam)=%.3g Q(lamp)=%.3g n_d=%.3g  n/(v^2 Q(lam))=%.3g'%(Ql,Qlp,nd,nd/(v*v*Ql)))
