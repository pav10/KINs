import cypari2,sys
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def Fib(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
m,t=int(sys.argv[1]),int(sys.argv[2]); v,u=Fib(m),Fib(m-1)
x=pari('x'); f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
# exact rational isolation: polrootsreal with high precision + exact sign checks at rational points
r=sorted(pari.polrootsreal(f,precision=2000))
lam=(1+pari.sqrt(5,precision=2000))/2; lamp=-1/lam
eta=1/(v*(pari.sqrt(5,precision=2000)*v-1))
print('psi1<x0',r[0]< pari(-u)/v,' d1/eta',float((r[0]-lamp)/eta),' d5/eta',float((lam-r[4])/eta), ' d5*v^2',float((lam-r[4])*v*v))
# exact sign-change certificate for the outer two roots using rational brackets
from fractions import Fraction as Fr
co=[int(pari.polcoef(f,i)) for i in range(6)]
fe=lambda q: sum(c*q**i for i,c in enumerate(co))
x0=Fr(-u,v); lo=Fr(str(pari.floor(lamp*10**60)))/10**60
print('exact: f(lo)<0<f(x0)',fe(lo)<0<fe(x0), ' lo>lam\' - 1e-60')
s=t/v; h=Fr(3,v*v)/(Fr(u,v)*(Fr(u,v)-Fr(t,v)))
print('exact f(h)<0, f(0)>0',fe(h)<0, fe(Fr(0))>0, ' psi2 < h', r[1]<pari(h.numerator)/h.denominator)
