# exact: A(V) = f(V)^2 + k(V), k linear in V; find all V with k(V) | 4 f(V) via divisors of the resultant constant
import sys, json, sympy as sp
from math import isqrt, gcd
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
Vs=sp.symbols('V')
def matP(P):
    M=sp.eye(2)
    for x in P: M=M*sp.Matrix([[x,1],[1,0]])
    return M
def run(a,b,c,r,W):
    L=[b]+[a,b]*r; P=L[::-1]+[Vs]+list(W)+[Vs]+L
    M=sp.expand(matP(P)); h,g=M[0,0],M[0,1]
    A=sp.Poly(sp.expand(g**2+a*g*h-c*c*h*h),Vs)
    c4,c3,c2,c1,c0=[A.coeff_monomial(Vs**k) for k in (4,3,2,1,0)]
    al=sp.sqrt(c4); assert al.is_integer
    be=sp.Rational(c3,2*al); ga=(c2-be**2)/(2*al)
    f=al*Vs**2+be*Vs+ga; k=sp.expand(A.as_expr()-f**2)
    # scale to integers: 2f, 4k  (4A = (2f)^2 + 4k); denominators
    den=sp.lcm([sp.fraction(sp.Rational(x))[1] for x in sp.Poly(f,Vs).all_coeffs()])
    F=sp.expand(den*f); K=sp.expand(den**2*k)   # den^2 A = F^2 + K
    kp=sp.Poly(K,Vs); kc=kp.all_coeffs()
    if len(kc)!=2: return None
    alpha,beta=int(kc[0]),int(kc[1])
    g0=gcd(alpha,beta); alpha//=g0; beta//=g0
    # condition we test: K(V) | 4F(V) (RD for den^2 A); then alpha V + beta | 4 F(V) * alpha^2 -> | N0
    Fp=sp.Poly(F,Vs); N0=int(sp.expand(4*Fp.as_expr().subs(Vs,sp.Rational(-beta,alpha))*alpha**2))
    out=[]
    if N0==0: return 'N0=0'
    for d in pari.divisors(abs(N0)):
        d=int(d)
        for sd in (d,-d):
            if (sd-beta)%alpha==0:
                V=(sd-beta)//alpha
                if V>a:
                    Kv=int(K.subs(Vs,V)); Fv=int(F.subs(Vs,V))
                    if Kv!=0 and (4*Fv)%Kv==0: out.append((V,Kv//den**2 if Kv%den**2==0 else sp.Rational(Kv,den**2)))
    return dict(alpha=alpha,beta=beta,N0digits=len(str(abs(N0))),sols=[(V,str(k)) for V,k in out])
for (a,b,c) in [(4,4,1),(9,9,1),(1,1,1),(3,3,1),(8,2,2),(4,1,2),(5,5,1),(8,8,1),(12,3,2),(9,1,3),(1,1,2),(2,2,2),(16,4,2),(18,2,3),(27,3,3),(7,7,1),(12,12,1)]:
    if a%4==2 and c%2==1: continue
    for r in (2,3):
        res=run(a,b,c,r,[])
        print((a,b,c),r,res,flush=True)
