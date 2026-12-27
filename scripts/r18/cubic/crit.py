from fractions import Fraction as Fr
import itertools
# rho(r) = c0/c1 for rational critical point r of -L/P, P=x^3-2x^2+1
res=[]
for q in range(1,40):
  for p in range(-120,121):
    from math import gcd
    if gcd(p,q)!=1: continue
    r=Fr(p,q)
    den=3*r*r-4*r
    if den==0: continue
    rho=(-2*r**3+2*r*r+1)/den
    if -1<rho<Fr(618,1000):
      c1=rho.denominator; c0=rho.numerator
      e=c1+c0
      P=r**3-2*r*r+1
      nstar=-(c1*r+c0)/P if P!=0 else None
      res.append((c1+abs(c0),r,c1,c0,e,nstar))
res.sort()
for x in res[:30]: print(x)
