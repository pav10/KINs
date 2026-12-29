import sympy as sp
V,w,a,b,c=sp.symbols('V w a b c',positive=True)
s=sp.symbols('s')  # s = sqrt(e)
def M(x): return sp.Matrix([[x,1],[1,0]])
def run(Xl, abc=None):
    aa,bb,cc = abc if abc else (b*c**2,b,c)
    e=aa**2+4*cc**2
    rho=(aa+s)/2; rhop=(aa-s)/2
    Mx=sp.eye(2)
    for x in Xl: Mx=Mx*M(x)
    Y=M(bb)*Mx*M(bb)
    # coords (z,x) <-> x + z*rho ; xi=1 -> (0,1); xi=rho -> (1,0)
    def psi(v):
        u=Y*sp.Matrix(v); return u[1]+u[0]*rho
    p1=psi([0,1]); pr=psi([1,0])
    mu=(pr-rhop*p1)/(rho-rhop); nu=(rho*p1-pr)/(rho-rhop)
    def red(z):
        z=sp.expand(z); z=z.subs(s**4,e**2).subs(s**3,e*s).subs(s**2,e); return sp.simplify(z)
    nup=nu.subs(s,-s); mup=mu.subs(s,-s)
    kap=red(sp.expand(mu*nup)); Nmu=red(mu*mup); Nnu=red(nu*nup)
    return sp.factor(kap), sp.factor(Nmu), sp.factor(Nnu), e
for abc in [(4,4,1),(9,9,1),(1,1,1),None]:
  for Xl in [[V,V],[V,w,w,V]]:
    kap,Nmu,Nnu,e=run(Xl,abc)
    kap=sp.collect(sp.expand(kap),s)
    print(abc,Xl,'\n  mu*nu\'=',kap,'\n  Nmu=',Nmu,' Nnu=',Nnu)
