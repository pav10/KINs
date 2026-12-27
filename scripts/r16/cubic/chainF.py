"""Chain p_k = F_{2k-1} + F_{2k} psi in L = I_F O_K, F = n(x^2-ax-1)(x-t)+x+q.  Tests indecomposability in L (exact)."""
import sys; sys.path.insert(0,'.')
from cub import *
def setup(a,t,q,n):
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+x+{q}')
    h=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    nf=pari.nfinit(h)
    y=pari.Mod(pari('x'),h); psi=y/n
    I=pari.idealadd(nf,1,pari.lift(psi))       # HNF in nf.zk coordinates (fractional)
    basis=[pari.Mod(pari.lift(pari.nfbasistoalg(nf,pari.Col([I[i,j] for i in range(3)]))),h) for j in range(3)]
    L=Field(h,[pari.lift(b) for b in basis])
    L.zk=basis
    return L,psi,nf,h
def chain(a,t,q,n,J):
    L,psi,nf,h=setup(a,t,q,n)
    seq={-1:1,0:0}
    for k in range(1,200): seq[k]=a*seq[k-1]+seq[k-2]
    for k in range(-2,-200,-1): seq[k]=seq[k+2]-a*seq[k+1]
    out=[]
    for k in range(-J,J+1):
        p=seq[2*k-1]+seq[2*k]*psi
        assert tp(p)
        out.append(L.indec(p))
    return out,L,psi,nf,h,seq
if __name__=='__main__':
    a,t,q,n,J=[int(s) for s in sys.argv[1:6]]
    out=chain(a,t,q,n,J)[0]
    print(n,''.join('1' if o else '0' for o in out), sum(out))
