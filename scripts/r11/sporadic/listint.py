from common import *
from sympy import divisors
for q in range(2,40):
  for n in range(2,5):
    for A in divisors(q*q-1):
      B=(q*q-1)//A
      if q**(2*n)*A>3*10**6: continue
      B_,c0,disc,D,ok=field(A,q,n)
      if ok: print(A,q,n,B,D,'even' if disc!=D else '', 'INT' if 1<A<q*q-1 else '')
