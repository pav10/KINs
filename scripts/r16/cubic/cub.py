"""Cubic tools: exact indecomposability test via the scaled trace form Tr(x y / alpha^2) (box ⊂ ball radius sqrt(n))."""
import cypari2
from fractions import Fraction as F
from math import lcm
from fp import fincke_pohst
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def fr(g): return F(int(pari.numerator(g)),int(pari.denominator(g)))
def tp(z):
    cp=pari.charpoly(z); n=int(pari.poldegree(cp))
    return all((-1)**(n-i)*cp[i]>0 for i in range(n))
class Field:
    def __init__(self,pol,zk=None):
        self.pol=pari(pol)
        self.zk=[pari.Mod(pari.lift(pari.Mod(z,self.pol)),self.pol) for z in (zk if zk is not None else pari.nfbasis(self.pol))]
        self.n=len(self.zk)
    def elt(self,c): return sum(int(a)*b for a,b in zip(c,self.zk))
    def coords(self,z):
        # coordinates in zk
        M=pari.matrix(self.n,self.n,[pari.polcoef(pari.lift(b),i) for i in range(self.n) for b in self.zk])
        v=pari.vector(self.n,[pari.polcoef(pari.lift(z),i) for i in range(self.n)])
        return list(M**-1*v.mattranspose())
    def below(self,al):
        """all beta in O with 0 << beta << al (excluding 0, al)."""
        ai=al**-2
        G=[[fr(pari.trace(b*c*ai)) for c in self.zk] for b in self.zk]
        den=lcm(*[x.denominator for r in G for x in r])
        Gi=pari.matrix(self.n,self.n,[int(x*den) for r in G for x in r])
        U=pari.qflllgram(Gi); Gr=U.mattranspose()*Gi*U
        Gq=[[F(int(Gr[i,j]),den) for j in range(self.n)] for i in range(self.n)]
        out=[]
        for w in fincke_pohst(Gq,self.n):
            c=[sum(int(U[i,k])*w[k] for k in range(self.n)) for i in range(self.n)]
            be=self.elt(c)
            for s in (1,-1):
                b=s*be
                if tp(b) and tp(al-b): out.append(b)
        return out
    def indec(self,al):
        return tp(al) and len(self.below(al))==0
    def issq(self,z):
        return bool(pari.issquare(pari.Mod(pari.lift(z),self.pol))) if False else self._issq(z)
    def _issq(self,z):
        # z in K square? factor x^2 - z over K
        nf=self.nf()
        return int(pari.nfissquare(nf,pari.lift(z)))==1 if hasattr(pari,'nfissquare') else None
    def nf(self):
        if not hasattr(self,'_nf'): self._nf=pari.nfinit(self.pol)
        return self._nf
def issquare_K(nf,pol,z):
    y=pari('y')
    f=pari.nffactor(nf, pari('y^2')-pari.subst(pari.lift(z),'x',pari('x')))
    return int(pari.matsize(f)[0])==2 or int(pari.poldegree(f[0,0]))==1
