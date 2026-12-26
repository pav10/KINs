import sys; sys.path.insert(0,'.')
from chainF import *
a,t,q,n,k=[int(s) for s in sys.argv[1:6]]
L,psi,nf,h=setup(a,t,q,n)
seq={-1:1,0:0}
for i in range(1,50): seq[i]=a*seq[i-1]+seq[i-2]
for i in range(-2,-50,-1): seq[i]=seq[i+2]-a*seq[i+1]
p=seq[2*k-1]+seq[2*k]*psi
rts=sorted([pari.real(r) for r in pari.polroots(h)])
E=lambda z:[float(pari.subst(pari.lift(z),'x',r)) for r in rts]
print('p',E(p))
for b in L.below(p)[:5]:
    print('b', pari.subst(pari.lift(b),'x',pari('x')*n), E(b))
