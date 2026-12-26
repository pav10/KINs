# test: for M = Od + Oe with Q(d) = (0,mu,nu), the operator T = p^{-1} rt/nu + a on d^perp/d has charpoly f(x)(x - mu/nu)
import sympy as sp, random
x=sp.symbols('x')
def run(a,mu,nu,al,be,seed):
    b=2*a+3
    # basis of O: 1, phi, theta ; multiplication via rho-polynomials
    r=sp.symbols('r'); f=r*(r-a)*(r-b)-1
    phi=a-r; th=r*(r-a)
    el=lambda c: c[0]+c[1]*phi+c[2]*th
    def coords(e):  # e polynomial in r -> (c,m,n)
        e=sp.Poly(sp.rem(sp.expand(e),f,r),r)
        c0,c1,c2=[e.coeff_monomial(r**k) for k in range(3)]
        n=c2; rr=c1+a*c2
        return (c0+a*rr, -rr, n)
    G=[[el((0,mu,nu)),el(be)],[el(be),el(al)]]
    basis=[(i,k) for i in range(2) for k in range(3)]  # vector rho^k * e_i
    def B(u,v):
        (i,k),(j,l)=u,v
        return coords(r**(k+l)*G[i][j])
    Pm=sp.Matrix(6,6,lambda s,t: B(basis[s],basis[t])[0])
    Rm=sp.Matrix(6,6,lambda s,t: B(basis[s],basis[t])[2])
    dvec=sp.Matrix([1,0,0,0,0,0])
    # d-perp
    row=(dvec.T*Pm)
    ns=row.nullspace()   # 5 vectors spanning d^perp (rational)
    # choose complement of d inside d^perp: drop component along d
    W=[v for v in ns]
    # build basis of d^perp containing d
    Mb=sp.Matrix.hstack(dvec,*W)
    # pick 4 vectors independent mod d
    sel=[]
    cur=sp.Matrix.hstack(dvec)
    for v in W:
        t=sp.Matrix.hstack(cur,v)
        if t.rank()>cur.rank(): sel.append(v); cur=t
    S=sp.Matrix.hstack(*sel)
    P4=S.T*Pm*S
    rd=(Rm*dvec)
    R4=nu*(S.T*Rm*S)-(S.T*rd)*(S.T*rd).T
    T=P4.inv()*R4/nu+a*sp.eye(4)
    cp=sp.factor(T.charpoly(x).as_expr())
    target=sp.expand((x*(x-a)*(x-b)-1)*(x-sp.Rational(mu,nu)))
    print(a,mu,nu,'match' if sp.expand(T.charpoly(x).as_expr()-target)==0 else 'NO', cp)
run(5,7,1,(1,2,3),(0,-3,1),0)
run(7,10,2,(1,5,4),(0,-4,-1),0)
run(6,13,3,(2,1,7),(1,2,-3),0)
