# Independent re-derivation of Lemma 1.1 via rational parametrisation of the Cassini conic v^2-uv-u^2=1.
import sympy as sp
k,j,x=sp.symbols('k j x')
u=(1-2*k)/(k**2-k-1); v=sp.cancel(1+k*u)
assert sp.simplify(v**2-u*v-u**2-1)==0
E=14*u**3+15*u**2*v+12*u+4*v
kap=13*u**3+16*u**2*v+12*u+4*v
W=3*u+2*v
q2=u**2*j; q1=(u+j*E)/v; q0=1-q2-q1; n=v*kap*j
A3,A2,A1,A0=n,-2*n+q2,q1,n+q0
D=A2**2*A1**2-4*A3*A1**3-4*A2**3*A0-27*A3**2*A0**2+18*A3*A2*A1*A0
D=sp.factor(sp.cancel(D))
print('factored disc over Q(k):'); 
fl=sp.factor_list(sp.numer(sp.together(D)))
for fa,e in fl[1]:
    print('  factor deg_j=',sp.degree(fa,j),'deg_k=',sp.degree(fa,k),'mult',e)
# compare with the claimed form j (u^2W^2 j-4) Quad/v^2, Quad = a j^2 + b j + c with c = u^3 kappa
l=u**2*W**2*j-4
Quad=sp.cancel(D*v**2/(j*l))
QP=sp.Poly(sp.numer(sp.together(Quad)),j); dq=sp.denom(sp.together(Quad))
print('Quad is a polynomial of degree',QP.degree(),'in j')
cc=sp.cancel(Quad.subs(j,0)); print('c == u^3 kappa:', sp.cancel(cc-u**3*kap)==0)
# check claimed a,b from family.py (read-only import just to compare)
import sys; sys.path.insert(0,'../CG')
import family as fm
sub={fm.U:u,fm.V:v}
aC=sp.cancel(fm.A_.subs(sub)); bC=sp.cancel(fm.B_.subs(sub))
print('Quad == a j^2+b j+c (family.py a,b):', sp.cancel(Quad-(aC*j**2+bC*j+u**3*kap))==0)
# irreducibility of Quad over Q(k)? discriminant
Dl=sp.factor(sp.cancel(bC**2-4*aC*u**3*kap))
print('Delta(k) factored:',Dl)
