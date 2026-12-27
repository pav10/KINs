import sympy as sp
x,y,q2,q1,t=sp.symbols('x y q2 q1 t')
def fam(m):
    F=[0,1]
    for i in range(m): F.append(F[-1]+F[-2])
    v,u=F[m],F[m-1]
    P=(x**2-x*y-y**2)*(x-y)
    Q=q2*x**2+q1*x*y+(1-q2-q1)*y**2
    n1=q1*v+q2*(v-u)-u
    n=v*n1
    Fm=sp.expand(n*P+y*Q)
    assert sp.expand(Fm.subs({x:-u,y:v})-v)==0
    f=Fm.subs(y,1)
    D=sp.discriminant(sp.Poly(f,x))
    return v,u,n1,Fm,sp.expand(D)
for m in (5,7):
    v,u,n1,Fm,D=fam(m)
    print(m,v,u,'n1=',n1)
    print(sp.factor_list(D))
    print('total deg',sp.Poly(D,q2,q1).total_degree())
