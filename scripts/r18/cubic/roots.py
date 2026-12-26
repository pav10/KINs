import mpmath as mp
from fractions import Fraction as Fr
from scanr import Pr, fib
mp.mp.dps=60
m=21; v=fib(m); u=fib(m-1)
# C(c1) on q2=0: n=v(c1 v-u); C=(n-c1)^2(5n-4c1)-22n^2+18c1 n-27n
c=mp.mpf
def C(c1):
    n=v*(c1*v-u); return (n-c1)**2*(5*n-4*c1)-22*n*n+18*c1*n-27*n
import sympy as sp
X=sp.symbols('X'); nn=v*(X*v-u)
poly=sp.Poly(sp.expand((nn-X)**2*(5*nn-4*X)-22*nn**2+18*X*nn-27*nn),X)
rts=[complex(z) for z in poly.nroots(n=40,maxsteps=2000)]
print('roots c1:',rts, 'u/v=',u/v)
for z in rts:
    if abs(z.imag)>1e-20: continue
    c1=z.real; n=v*(c1*v-u)
    f=sp.Poly(n*(X**3-2*X**2+1)+c1*X+(1-c1),X)
    print(' c1=%.12g n=%.6g'%(c1,n),'F roots',[complex(w) for w in f.nroots(n=30,maxsteps=2000)])
