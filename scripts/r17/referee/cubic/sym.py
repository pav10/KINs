import sympy as sp
x,y,n,c,u,v,g=sp.symbols('x y n c1 u v g')
f=n*(x**2-x-1)*(x-1)+c*x+(1-c)
h=g**3+(n-c)*g**2+n*g-n
# h(g)=0 for g=-1/(psi-1): check g^3 f(1-1/g) proportional to h
print('g^3 f(1-1/g) =', sp.factor(sp.expand(g**3*f.subs(x,1-1/g))), ' h =',h)
D=sp.discriminant(f,x); Dh=sp.discriminant(h,g)
C=(n-c)**2*(5*n-4*c)-22*n**2+18*c*n-27*n
print('disc f - disc h =',sp.expand(D-Dh),'  disc h - n*C =',sp.expand(Dh-n*C))
# C as polynomial in c1 with n = v(c1 v - u)
Cc=sp.expand(C.subs(n,v*(c*v-u)))
P=sp.Poly(Cc,c); print('deg_c1 C =',P.degree(),' lead =',sp.factor(P.LC()))
F=[0,1]
for i in range(200): F.append(F[-1]+F[-2])
bad=[]
for m in range(5,140,2):
    uu,vv=F[m-1],F[m]
    Cm=sp.Poly(Cc.subs({u:uu,v:vv}),c)
    fl=sp.factor_list(Cm.as_expr())
    irr=(len(fl[1])==1 and fl[1][0][1]==1 and sp.degree(fl[1][0][0],c)==3)
    dc=sp.discriminant(Cm.as_expr(),c)
    res=sp.resultant(Cm.as_expr(),c*vv-uu,c)
    if not irr or dc==0 or res==0: bad.append((m,irr,dc==0,res))
print('m in [5,139] odd with C reducible / disc_c1 C = 0 / Res = 0:',bad)
# disc_c1(C) as polynomial in u,v ; reduce on conic
dc=sp.factor(sp.discriminant(Cc,c)); print('disc_c1 C =',dc)
print('Res_c1(n1,C) =',sp.factor(sp.resultant(Cc,c*v-u,c)))
