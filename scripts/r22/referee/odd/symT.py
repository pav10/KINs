# Independent symbolic proof of Lemma T (iv): closed forms of m and N(kappa)
import sympy as sp
b,c,u,v,w,s=sp.symbols('b c u v w s')
a=b*c**2; e=a**2+4*c**2
rho=(a+s)/2; rhop=(a-s)/2          # s = sqrt(e)
def red(z):
    z=sp.expand(z); p=sp.Poly(z,s); out=0
    for (k,),co in p.terms(): out+=co*(e**(k//2))*(s**(k%2))
    return sp.expand(out)
Mb=sp.Matrix([[b,1],[1,0]]); MX=sp.Matrix([[u,v],[v,w]])
# check T^T = mult by tau on (z,x) coords
T=sp.Matrix([[a,1],[1,0]])*Mb
def elt(vec): return vec[1]+vec[0]*rho   # (z,x) -> x + z rho
tau=1+b*rho
for vec in ([1,0],[0,1]):
    lhs=elt(T.T*sp.Matrix(vec)); rhs=tau*elt(sp.Matrix(vec))
    assert red(lhs-rhs)==0
print('T^T = mult by tau: OK;  N(tau)=',sp.factor(red(tau*(1+b*rhop))))
Y=Mb*MX
psi=lambda vec: elt(Y*sp.Matrix(vec))
p1=psi([0,1]); pr=psi([1,0])
mu=(pr-rhop*p1)/(rho-rhop); nu=(rho*p1-pr)/(rho-rhop)
conj=lambda z: z.subs(s,-s)
def rat(z):  # z has denominators in s; rationalize by multiplying num/den
    n,d=sp.fraction(sp.together(z)); n2=red(n*conj(d)); d2=red(d*conj(d)); return sp.expand(n2/d2)
Nmu=sp.factor(rat(mu*conj(mu))); Nnu=sp.factor(rat(nu*conj(nu)))
# l from r=0 shape (b, X, b): M_P = M_b M_X M_b
MP=Mb*MX*Mb; h,g,h2=MP[0,0],MP[0,1],MP[1,1]
l=sp.expand(h2-c**2*h+a*g)
detX=u*w-v**2
print('N(mu)-N(nu) =',sp.factor(sp.simplify(Nmu-Nnu)),'  (should be det psi = -detX)')
print('e*N(nu)+l^2 =',sp.factor(sp.expand(e*Nnu+l**2)))
print('e*N(nu)+l^2*detX? =',sp.factor(sp.expand(e*Nnu*1+l**2)))
m=sp.simplify(Nmu+Nnu)
print('m + (2l^2+e)/e with detX=1:', sp.simplify((m+(2*l**2+e)/e).subs(w,(1+v**2)/u)))
NK=sp.simplify(Nmu*Nnu)
print('N(kappa)-l^2(l^2+e)/e^2 with detX=1:', sp.simplify((NK-l**2*(l**2+e)/e**2).subs(w,(1+v**2)/u)))
# A_r identity directly: A_r = N(tau^r psi(tau^{r+1})) = m + Tr(kappa tau^{2r+2}); also check vs matrix product for r=0..2
for r in range(3):
    Lr=[b]+[a,b]*r; M=sp.eye(2)
    for x in Lr[::-1]: M=M*sp.Matrix([[x,1],[1,0]])
    M=M*MX
    for x in Lr: M=M*sp.Matrix([[x,1],[1,0]])
    hh,gg=M[0,0],M[0,1]; A=sp.expand(gg**2+a*gg*hh-c**2*hh**2)
    kap=mu*conj(nu); tp=1+b*rhop
    rhs=m+kap*tau**(2*r+2)+conj(kap)*tp**(2*r+2)
    print('r',r,'A_r - (m+Tr(kappa tau^{2r+2})) =',sp.simplify(rat(rhs)-A))
