"""psi root of g = n(x^2-ax-1)(x-t) + x + q ; lattice G = alpha(I + psi X), alpha in denominator ideal of psi."""
import sys, itertools; sys.path.insert(0,'.')
from cub import *
a,t,n,q=[int(s) for s in sys.argv[1:5]]; J=int(sys.argv[5]) if len(sys.argv)>5 else 6
g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+x+{q}')
assert pari.polisirreducible(g)
nf=pari.nfinit(g)   # nfinit of nonmonic: use polredabs route
# monic model: y = n x  -> h(y) = n^2 g(y/n)
h=pari.subst(g,'x',pari('x')/n)*n**2
h=pari.Pol(h)
K=Field(h)
nfK=pari.nfinit(h)
print('disc',pari.nfdisc(h),'roots psi',[float(pari.real(r)) for r in pari.polroots(g)], 'h',pari.nfinit(h)[0] if False else '')
y=pari.Mod(pari('x'),h); psi=y/n
# denominator ideal: {alpha in O: alpha*psi in O}
idpsi=pari.idealhnf(nfK, pari.lift(psi))
num,den=pari.idealnumden(nfK,idpsi)
Jd=den
print('N(den)',pari.idealnorm(nfK,Jd), 'class trivial?', )
# small elements of den ideal: LLL basis wrt T2
B=pari.idealhnf(nfK,Jd)
zk=pari.nfbasis(h)
els=[pari.Mod(sum(int(B[i,j])*pari.Mod(zk[i],h) for i in range(3)),h) for j in range(3)]
seq={-1:1,0:0}
for k in range(1,80): seq[k]=a*seq[k-1]+seq[k-2]
for k in range(-2,-80,-1): seq[k]=seq[k+2]-a*seq[k+1]
roots=[pari.real(r) for r in pari.polroots(h)]
def emb(z): return [float(pari.subst(pari.lift(z),'x',r)) for r in roots]
# get LLL-reduced basis of ideal under T2
G=pari.matrix(3,3,[pari.trace(u*v) for u in els for v in els])
U=pari.qflllgram(G)
els=[sum(int(U[i,j])*els[i] for i in range(3)) for j in range(3)]
cands=[]
R=4
for c in itertools.product(range(-R,R+1),repeat=3):
    al=sum(ci*e for ci,e in zip(c,els))
    if al==0 or not tp(al): continue
    if not tp(al*(1+psi*0)): continue
    cands.append((int(pari.norm(al)),c,al))
cands.sort(key=lambda z:z[0])
seen=set()
for Nn,c,al in cands[:12]:
    lst=[]
    for k in range(-J,J+1):
        v=al*(seq[2*k-1]+seq[2*k]*psi)
        assert tp(v)
        lst.append(1 if K.indec(v) else 0)
    print(Nn,[round(x,3) for x in emb(al)],''.join(map(str,lst)),flush=True)
