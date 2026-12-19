from sympy import *
a,y=symbols('a y')
b=2*a+3
f=expand(y*(y-a)*(y-b)-1)
def red(h): return Poly(rem(expand(h),f,y),y)
def tr(h):  # Tr(h/f')
    return expand(red(h).coeff_monomial(y**2))
def vec(h):
    p=red(h); return [p.coeff_monomial(1),p.coeff_monomial(y),p.coeff_monomial(y**2)]
u=expand((y-a)*(y-b)); w=expand(y*(a-y)**2); uw=expand((a-y)**2)
print('u*rho=',vec(u*y)); 
c0,c1,c2=symbols('c0 c1 c2'); h=c0+c1*y+c2*y**2
for name,V,lev in (('T1',[1,u,uw],1),('T2',[1,w,uw],a)):
    s=solve([tr(h*v)-lev for v in V],[c0,c1,c2])
    hs=factor(h.subs(s)); print(name,'delta*f\' =',hs, ' coeffs', [factor(s[c]) for c in (c0,c1,c2)])
    M=Matrix([vec(v) for v in V]); print('  det',factor(M.det()))
    print('  Res(f,h)=N(delta)*disc', factor(resultant(f,h.subs(s),y)))
