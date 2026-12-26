import sympy as sp
x,c=sp.symbols('x c')
def fib(m):
    a,b=0,1
    for _ in range(m): a,b=b,a+b
    return a
for m in (11,13,17):
    v=fib(m); u=fib(m-1); n=v*v*(c-1)
    f=n*x**4-2*n*x**3+c*x**2+(n-c)*x-1
    D=sp.discriminant(sp.Poly(f,x))
    fl=sp.factor_list(D)
    print(m, fl[0], [(sp.degree(fa,c),e) for fa,e in fl[1]])
for m in (11,13,17,19):
    v=fib(m); u=fib(m-1); n=v*v*(c-1)
    f=n*x**4-2*n*x**3+c*x**2+(n-c)*x-1
    D=sp.discriminant(sp.Poly(f,x))
    print(m,'u,v',u,v,sp.factor(D))
