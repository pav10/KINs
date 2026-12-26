import math
from fractions import Fraction as Fr
from scanr import Pr, fib, lam, lamp
m=21; v=fib(m); u=fib(m-1)
cands=[]
for j in range(m-6,m+7):
    Fj=fib(j); Fj1=fib(j+1); Fjm=fib(j-1)
    cands += [('lam',j,Fr(Fj1,Fj)),('lamp',j,Fr(-Fjm,Fj))]
for N in [v, v*v//7, v*v, 5*v*v, v**3]:
    cands += [('one',N,1+Fr(1,N)),('one-',N,1-Fr(1,N))]
for name,j,r in cands:
    p=Pr(r,u,v)
    if p is None: print(name,j,'degenerate'); continue
    d2=p[0]; d1=p[1]-Fr(u,v)
    al=d2; be=d2+d1
    Ql=(lam-1)*(float(al)*lam+float(be)); Qlp=(lamp-1)*(float(al)*lamp+float(be))
    nd=v*(p[1]*v+p[0]*(v-u)-u)
    print(name,j, 'Q(lam)=%.3g Q(lamp)=%.3g n=%.3g n/(v^2|Qlp|)=%.3g'%(Ql,Qlp,float(nd),float(nd)/(v*v*abs(Qlp)) if Qlp else 0), 'den bits',math.lcm(d2.denominator,d1.denominator).bit_length())
