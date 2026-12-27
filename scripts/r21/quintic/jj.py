from fam import *
m,t=int(sys.argv[1]),int(sys.argv[2])
f,u,v=fam(m,t)
D=pari.poldisc(f); fa=pari.factor(D)
print('disc fact',fa, all(pari.isprime(p) for p in fa[0]))
zk=pari.nfbasis([f,fa[0]])
print('dK',pari.nfdisc([f,fa[0]])==D)
x=pari('x')
psi=pari.Mod(x,f); zeta=u+v*psi
# J = zeta psi O_K: basis elements, in power basis coordinates
Jb=[pari.lift(zeta*psi*pari.Mod(w,f)) for w in zk]
M=pari.matrix(5,5,[pari.polcoef(Jb[j],i) for i in range(5) for j in range(5)])
den=pari.denominator(M)
H=pari.mathnf(M*den)
print('den',den); print(H/den)
