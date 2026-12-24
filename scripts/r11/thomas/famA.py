"""Theorem B, subfamily k = 5: a = (g^2+26)/5, g = +-3 mod 10; targets x_{a-1,h+-g}, x_{a-3,h+-g+2}, h=(a+3)/2.
(1) norms as polynomials in g; find a prime l and residue g0 mod l such that all 6 pairwise norm products are quadratic non-residues mod l
    => for all g = g0 (mod l) the 4 values lie in 4 distinct classes of K^x/<rho>K^x2 (N(rho)=1), hence 8 classes with rho.
(2) exact pure-integer check of everything for the members with g <= G."""
import sys
from sympy import symbols, expand, resultant, Poly, Rational, factor
from itertools import combinations
g,y=symbols('g y')
a=(g**2+26)/5; b=2*a+3; f=expand(y*(y-a)*(y-b)-1); h=(a+3)/2
def X(m,n): return 1+m*(a-y)+n*y*(y-a)
T=[X(a-1,h+g),X(a-1,h-g),X(a-3,h+g+2),X(a-3,h-g+2)]
N=[Poly(expand(-resultant(f,t,y)),g) for t in T]     # N(t) = -Res_y(f,t) up to sign convention; fix sign numerically
from sympy import nroots
def normnum(gv,idx):
    av=(gv*gv+26)//5
    import mpmath as mp
    rts=mp.polyroots([1,-(3*av+3),av*(2*av+3),-1],maxsteps=500,extraprec=300)
    hv=(av+3)//2; mm,nn=[(av-1,hv+gv),(av-1,hv-gv),(av-3,hv+gv+2),(av-3,hv-gv+2)][idx]
    return int(mp.nint(mp.re(mp.fprod([1+mm*(av-r)+nn*r*(r-av) for r in rts]))))
sgn=[1 if N[i].eval(7)==normnum(7,i) else -1 for i in range(4)]
N=[sgn[i]*N[i] for i in range(4)]
assert all(N[i].eval(gv)==normnum(gv,i) for i in range(4) for gv in (3,7,13,17))
for i in range(4): print('N%d(g) ='%i, factor(N[i].as_expr()))
def leg(v,l): v%=l; return 0 if v==0 else (1 if pow(v,(l-1)//2,l)==1 else -1)
found=None
for l in [q for q in range(7,400) if all(q%d for d in range(2,int(q**.5)+1))]:
    inv5=pow(5,-1,l)
    for g0 in range(l):
        vals=[int(Poly(n_.as_expr(),g,modulus=l).eval(g0)) for n_ in N] if False else None
        vs=[]
        for n_ in N:
            # evaluate rational-coefficient polynomial mod l
            s=0
            for (e,),c in n_.terms():
                c=Rational(c); s+=int(c.p)*pow(int(c.q),-1,l)*pow(g0,e,l)
            vs.append(s%l)
        if all(leg(vs[i]*vs[j],l)==-1 for i,j in combinations(range(4),2)): found=(l,g0); break
    if found: break
print('prime witness: l, g0 =',found)
