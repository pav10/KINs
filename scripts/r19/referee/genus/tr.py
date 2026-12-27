# exact check of transfer identity: N(Aξ²+Fη²) = N(A)(Nξ)² + N(F)(Nη)² + Tr(A F' β²), β = ξη'
import random
from fractions import Fraction as Fr
random.seed(3)
def m(D,u,v): return (u[0]*v[0]+D*u[1]*v[1], u[0]*v[1]+u[1]*v[0])
def c(u): return (u[0],-u[1])
def N(D,u): return u[0]**2-D*u[1]**2
def ad(u,v): return (u[0]+v[0],u[1]+v[1])
bad=0
for _ in range(20000):
    D=random.choice([2,3,6,7,11,14,23,31]); r=lambda: (Fr(random.randint(-9,9),random.randint(1,4)),Fr(random.randint(-9,9),random.randint(1,4)))
    A,F,x,e=r(),r(),r(),r()
    Q=ad(m(D,A,m(D,x,x)), m(D,F,m(D,e,e)))
    b=m(D,x,c(e)); t=m(D,m(D,A,c(F)),m(D,b,b))
    if N(D,Q)!=N(D,A)*N(D,x)**2+N(D,F)*N(D,e)**2+2*t[0]: bad+=1
print("bad",bad)
