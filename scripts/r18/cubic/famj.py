import sympy as sp
from scanr import fib
j,x=sp.symbols('j x')
def famj(m):
    v=fib(m); u=fib(m-1)
    E=14*u**3+15*u**2*v+12*u+4*v
    kap=13*u**3+16*u**2*v+12*u+4*v
    return v,u,E,kap
def poly_f(m,jj=j):
    v,u,E,kap=famj(m)
    q2=u**2*jj; q1=(u+jj*E)/sp.Integer(v); q0=1-q2-q1
    n=v*kap*jj
    return sp.expand(n*(x**3-2*x**2+1)+q2*x**2+q1*x+q0)
if __name__=='__main__':
  for m in (11,17,23,29):
    v,u,E,kap=famj(m)
    f=poly_f(m)
    D=sp.discriminant(sp.Poly(f,x))
    fl=sp.factor_list(D)
    print('m',m,'u,v',u,v,'W',3*u+2*v)
    print('  const',fl[0])
    for fa,e in fl[1]:
        print('  ',e,sp.Poly(fa,j).all_coeffs() if sp.degree(fa,j)<=1 else ('quad disc', sp.factorint(sp.discriminant(fa,j)), sp.Poly(fa,j).all_coeffs()))
