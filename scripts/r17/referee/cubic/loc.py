# independent Dedekind checks at 2,3 (L23) and local densities; R16 family (M) local conditions
import sympy as sp
from sympy import Poly, GF, symbols
Y=symbols('y')
def dedekind_maximal(coeffs, p):
    """coeffs of monic h (high->low) integers; True iff Z[root] is p-maximal (Dedekind criterion)."""
    h=Poly(coeffs,Y)
    hp=Poly(coeffs,Y,modulus=p)
    fl=hp.factor_list()[1]
    gbar=Poly(1,Y,modulus=p); hbar=Poly(1,Y,modulus=p)
    for fac,e in fl:
        gbar=gbar*fac; hbar=hbar*fac**(e-1)
    # lift: integer polys
    G=Poly([int(c)%p for c in gbar.all_coeffs()],Y); Hh=Poly([int(c)%p for c in hbar.all_coeffs()],Y)
    for fac,e in fl: pass
    prod=Poly(1,Y)
    for fac,e in fl: prod=prod*Poly([int(c)%p for c in fac.all_coeffs()],Y)**e
    Fq=(h-prod)
    assert all(int(c)%p==0 for c in Fq.all_coeffs())
    Fq=Poly([int(c)//p for c in Fq.all_coeffs()],Y) if not Fq.is_zero else Poly(0,Y)
    Fb=Poly([int(c) for c in Fq.all_coeffs()],Y,modulus=p)
    T=Poly([int(c) for c in hbar.all_coeffs()],Y,modulus=p)
    Gb=Poly([int(c) for c in gbar.all_coeffs()],Y,modulus=p)
    d=Fb.gcd(Gb).gcd(T)
    return d.degree()==0
F=[0,1]
for i in range(200): F.append(F[-1]+F[-2])
# Pisano period mod 36
per=next(k for k in range(1,200) if F[k]%36==0 and F[k+1]%36==1); print('Pisano(36)=',per)
ok=True
for m in range(25,25+2*per,2):
    u,v=F[m-1],F[m]
    for c1 in [1,37]:
        n=v*(c1*v-u)
        r=[dedekind_maximal([1,n-c1,n,-n],p) for p in (2,3)]
        if not all(r): ok=False; print('FAIL',m,c1,r)
print('L23 (c1 = 1 mod 36 gives 2,3-maximality for all odd m classes):',ok)
# Lemma Cmod: for odd p, n1*C nonzero mod p as polynomial in c1
c=symbols('c1')
def Cpoly(u,v):
    n=v*(c*v-u); return sp.expand((c*v-u)*((n-c)**2*(5*n-4*c)-22*n**2+18*c*n-27*n))
bad=[]
for m in range(5,80,2):
    u,v=F[m-1],F[m]; P=Poly(Cpoly(u,v),c)
    for p in sp.primerange(3,60):
        if Poly(P.all_coeffs(),c,modulus=p).is_zero: bad.append((m,p))
print('Cmod failures (m<80,p<60):',bad)
# R16 family (1,1,2,-1): disc = n*C(n,2)? local densities of (M) at 2,3
nn=symbols('n')
f16=nn*(Y**2-Y-1)*(Y-1)+2*Y-1
D16=sp.factor(sp.discriminant(f16,Y)); print('R16 family disc F_n =',D16)
for p in (2,3,5,7):
    res=[r for r in range(p*p) if (r*((r-2)**2*(5*r-8)-22*r*r+36*r-27*r))%(p*p)!=0]
    print(' p',p,'#n mod p^2 with p^2 not| n*C:',len(res))
