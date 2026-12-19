"""Symbolic verification (in a) of the 2-facet theorem for Z[rho], f = x(x-a)(x-2a-3) - 1."""
from sympy import *
a,y,z=symbols('a y z')
b=2*a+3
f=expand(y*(y-a)*(y-b)-1); fp=diff(f,y)
def red(h): return Poly(rem(expand(h),f,y),y)
def vec(h):
    p=red(h); return [factor(p.coeff_monomial(m)) for m in (1,y,y**2)]
def tr(h): return factor(red(h).coeff_monomial(y**2))   # Tr(h(rho)/f'(rho))  (Euler)
def inv(h):  # inverse of unit h(rho) in Z[rho]
    c=symbols('c0:3'); g=c[0]+c[1]*y+c[2]*y**2
    s=solve(red(h*g-1).all_coeffs(),c); return expand(g.subs(s))
ok=lambda cond,msg: print(('OK  ' if cond else 'FAIL'),msg)
# units
rho=y; u=inv(y); A=expand((a-y)**2); w=expand(y*A); uw=A
ok(red(u-(y-a)*(y-b)).is_zero,'u = rho^-1 = (rho-a)(rho-b)')
ok(red(inv(a-y)-y*(b-y)).is_zero,'(a-rho)^-1 = rho(b-rho)')
ok(red(w-1-(a+3)*y*(y-a)).is_zero,'w - 1 = (a+3) rho (rho-a)')
ok(red(uw-u-(a+3)*(y-a)).is_zero,'uw - u = (a+3)(rho-a)')
# normals
h1=y**2-(2*a+3)*y+1; h2=expand((a*y-1)*(y-b))
print('levels T1:',[tr(h1*v) for v in (1,u,uw)],' T2:',[tr(h2*v) for v in (1,w,uw)])
print('h2 coefficients', Poly(h2,y).all_coeffs(), ' (gcd(a,2a+3)|3, (a+1)(2a+1) = 1 mod 3 when 3|a => primitive)')
# total positivity: char poly of delta = h/f' : chi(z) = Res_y(f, z f' - h)/lead
for nm,h in (('delta1',h1),('delta2',h2)):
    chi=Poly(factor(resultant(f, z*fp-h, y)),z)
    cs=[factor(c) for c in chi.all_coeffs()]
    print(nm,'charpoly coeffs (z^3..z^0):',cs)
# dets (orientation): ordering T1=(1,u,uw), T2=(1,uw,w)
d1=Matrix([vec(v) for v in (1,u,uw)]).det(); d2=Matrix([vec(v) for v in (1,uw,w)]).det()
print('det T1 =',factor(d1),' det T2 =',factor(d2))
# edge (wall) convexity: apex of neighbour strictly above plane
chk={'diag: Tr(d1 w)-1':tr(h1*w)-1, 'diag: Tr(d2 u)-a':tr(h2*u)-a,
     'e[1,u]: Tr(d1 w^-1)-1':tr(h1*inv(w))-1, 'e[1,u]: Tr(d2 w*uw)-a':tr(h2*w*uw)-a,
     'e[1,w]: Tr(d2 rho)-a':tr(h2*y)-a, 'e[1,w]: Tr(d1 u*uw)-1':tr(h1*u*uw)-1}
for k,v in chk.items(): print(' ',k,'=',factor(v))
# lattice O/Lambda for T2: lambda = M^-1 x
M=Matrix([vec(v) for v in (1,w,uw)]).T; N=a*(a+3)
gr=(M.inv()*Matrix([0,1,0])).applyfunc(simplify)
print('T2: lambda(rho) =',list(gr),' ; minus (-1/N,1/N,-(a+3)/N) =',[simplify(gr[0]+1/N-a),simplify(gr[1]-1/N),simplify(gr[2]+(a+3)/N)])
gr2=(M.inv()*Matrix([0,0,1])).applyfunc(simplify)
print('T2: lambda(rho^2) - 2a*lambda(rho) =',[simplify(gr2[i]-2*a*gr[i]) for i in range(3)])
M1=Matrix([vec(v) for v in (1,u,uw)]).T
g1=(M1.inv()*Matrix([0,1,0])).applyfunc(simplify); g12=(M1.inv()*Matrix([0,0,1])).applyfunc(simplify)
print('T1: lambda(rho) =',list(g1),' lambda(rho^2)-lambda(rho)*k? ',list(g12))
