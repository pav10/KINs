import sympy as sp
x,y,q2,q1,t,r=sp.symbols('x y q2 q1 t r')
def fibs(m):
    F=[0,1]
    for i in range(m): F.append(F[-1]+F[-2])
    return F[m],F[m-1]
def setup(m,q2e,q1e):
    v,u=fibs(m)
    P=(x**2-x*y-y**2)*(x-y)
    Q=q2e*x**2+q1e*x*y+(1-q2e-q1e)*y**2
    n1=q1e*v+q2e*(v-u)-u
    return v,u,n1,sp.expand(v*n1*P+y*Q),Q
m=7
v,u,n1,F,Q=setup(m,q2,q1)
f=F.subs(y,1)
for rr in [0,1,2,-1,sp.Rational(1,2),3]:
    sol=sp.solve([f.subs(x,rr),sp.diff(f,x).subs(x,rr)],[q2,q1],dict=True)
    print(rr,sol)
