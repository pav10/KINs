import sympy as sp
r=sp.symbols('r')
def run(a,G):
    b=2*a+3; f=r*(r-a)*(r-b)-1; phi=a-r; th=r*(r-a)
    el=lambda c: c[0]+c[1]*phi+c[2]*th
    def coords(e):
        e=sp.Poly(sp.rem(sp.expand(e),f,r),r); c0,c1,c2=[e.coeff_monomial(r**k) for k in range(3)]
        rr=c1+a*c2; return (c0+a*rr,-rr,c2)
    G=[[el(G[i][j]) for j in range(2)] for i in range(2)]
    bas=[(i,k) for i in range(2) for k in range(3)]
    C=[[coords(r**(k+l)*G[i][j]) for (j,l) in bas] for (i,k) in bas]
    P,Q,R=[sp.Matrix(6,6,lambda s,t:C[s][t][z]) for z in range(3)]
    roots=sorted(sp.Poly(f,r).nroots())
    for x in roots:
        L=Q-x*R-(x**2-b*x)*P
        ev=sorted(sp.N(v) for v in L.evalf().eigenvals(multiple=True))
        print(a,'x=%.4f'%x,[round(float(sp.re(v)),4) for v in ev])
    # tp check
run(5,[[(1,2,3),(0,0,0)],[(0,0,0),(1,3,2)]])
