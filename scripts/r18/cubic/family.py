"""R18 family (scratch): m odd, m = 5 mod 6; v=F_m, u=F_{m-1}, W=3u+2v; j = 1/2 mod v.
q2 = u^2 j, q1 = (u + jE)/v, q0 = 1-q2-q1, n1 = kappa j, n = v n1,
F = n (x^2-xy-y^2)(x-y) + y (q2 x^2 + q1 x y + q0 y^2).
D(j) = j (u^2 W^2 j - 4) Quad(j) / v^2."""
import sympy as sp
U,V,J,X=sp.symbols('u v j x')
E_=14*U**3+15*U**2*V+12*U+4*V
K_=13*U**3+16*U**2*V+12*U+4*V
A_=(1458445*U**14 + 2359800*U**13*V + 4661114*U**12 + 5834274*U**11*V + 5817434*U**10 + 5532625*U**9*V + 3583915*U**8
    + 2503196*U**7*V + 1126535*U**6 + 542677*U**5*V + 166041*U**4 + 48580*U**3*V + 8724*U**2 + 1120*U*V + 64)
B_=2*(3963*U**10 + 6404*U**9*V + 13511*U**8 + 17169*U**7*V + 16320*U**6 + 14815*U**5*V + 8320*U**4 + 4802*U**3*V + 1600*U**2 + 450*U*V + 54)
C_=U**3*K_
def fib(m):
    a,b=0,1
    for _ in range(m): a,b=b,a+b
    return a
def data(m):
    v=fib(m); u=fib(m-1); W=3*u+2*v
    sub={U:u,V:v}
    E=int(E_.subs(sub)); kap=int(K_.subs(sub)); a=int(A_.subs(sub)); b=int(B_.subs(sub)); c=int(C_.subs(sub))
    return dict(m=m,u=u,v=v,W=W,E=E,kap=kap,a=a,b=b,c=c)
def coeffs(d,j):
    """integer cubic form coefficients of F(x,y) = A x^3 + B x^2 y + C x y^2 + Dd y^3, and n1, n."""
    u,v,E,kap=d['u'],d['v'],d['E'],d['kap']
    assert (2*j-1)%v==0
    q2=u*u*j; q1n=u+j*E; assert q1n%v==0; q1=q1n//v; q0=1-q2-q1
    n1=kap*j; n=v*n1
    # n*(x^2-xy-y^2)(x-y) = n*(x^3 -2x^2y +y^3);  y*Q = q2 x^2 y + q1 x y^2 + q0 y^3
    return (n, -2*n+q2, q1, n+q0), n1, n
def Dval(d,j):
    u,v,W=d['u'],d['v'],d['W']
    num=j*(u*u*W*W*j-4)*(d['a']*j*j+d['b']*j+d['c'])
    assert num%(v*v)==0
    return num//(v*v)
def disc_form(cf):
    a,b,c,dd=cf
    return b*b*c*c-4*a*c**3-4*b**3*dd-27*a*a*dd*dd+18*a*b*c*dd
if __name__=='__main__':
    # symbolic identity check (proof of the factorisation): v^6 disc(f) == v^4 j(u^2W^2j-4)Quad  mod Cassini
    q2=U**2*J; q1=(U+J*E_)/V; q0=1-q2-q1; n=V*K_*J
    a,b,c,dd=n,-2*n+q2,q1,n+q0
    disc=sp.expand((b*b*c*c-4*a*c**3-4*b**3*dd-27*a*a*dd*dd+18*a*b*c*dd)*V**2)
    rhs=sp.expand(J*(U**2*(3*U+2*V)**2*J-4)*(A_*J**2+B_*J+C_))
    G=sp.Poly(V**2-U**2-U*V-1,V)
    rem=sp.div(sp.Poly(sp.expand(disc-rhs),V),G)[1]
    print('identity disc(F) = j(u^2W^2j-4)Quad/v^2 mod Cassini:', rem.is_zero)
    # F(-u,v) = v identity
    x,y=sp.symbols('x y')
    Fxy=n*(x**2-x*y-y**2)*(x-y)+y*(q2*x**2+q1*x*y+q0*y**2)
    r2=sp.div(sp.Poly(sp.expand(sp.together(Fxy.subs({x:-U,y:V})-V)*V),V),G)[1]
    print('F(-u,v)=v mod Cassini:', r2.is_zero, ' F(1,1)=', sp.simplify(Fxy.subs({x:1,y:1})))
    for m in (11,17,23):
        d=data(m)
        for j in [(d['v']+1)//2+d['v']*s for s in range(1,4)]:
            cf,n1,nn=coeffs(d,j); assert disc_form(cf)==Dval(d,j)
    print('numeric disc check ok')
