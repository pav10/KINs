from fam import *
def Jprime(m,t):
    f,u,v=fam(m,t)
    x=pari('x')
    a=[pari.polcoef(f,5-i) for i in range(6)]
    om=[pari(1)]+[sum(a[j]*x**(k-j) for j in range(k)) for k in range(1,5)]
    psi=pari.Mod(x,f); zeta=u+v*psi
    Jb=[pari.lift(zeta*psi*w) for w in om]
    M=pari.matrix(5,5,[pari.polcoef(Jb[j],i) for i in range(5) for j in range(5)])
    den=pari.denominator(M)
    H=pari.mathnf(M*den)/den
    return H,u,v
for m in (11,13,15,17):
    v=Fib(m)
    for t in (int(0.43*v)+1,int(0.5*v),int(0.55*v)):
        H,u,v=Jprime(m,t)
        print(m,t,u,v,[str(H[i,j]) for i,j in ((2,2),(2,3),(3,3),(2,4),(3,4),(4,4))], 'e mod v',int(H[2,4])%v)
