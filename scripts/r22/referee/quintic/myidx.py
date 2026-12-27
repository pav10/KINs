# independent: index & HNF(J) via polredbest model, nfalgtobasis; HNF(J*) with J* = zeta psi Z[theta] directly
import sys, cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def Fib(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
m,t=int(sys.argv[1]),int(sys.argv[2]); v,u=Fib(m),Fib(m-1)
x=pari('x'); f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
P=pari.polredbest(f,1); h=P[0]; rt=pari.Mod(pari.lift(P[1]),h)
D=pari.poldisc(h); fa=pari.factor(abs(D)); assert all(pari.isprime(p) for p in fa[0])
nf=pari.nfinit([h,fa[0]]); assert len(pari.nfcertify(nf))==0
dK=pari('(z)->z.disc')(nf); Df=pari.poldisc(f)
idx2=Df/dK; print('m',m,'t',t,'disc f/d_K =',idx2,'issquare',pari.issquare(idx2))
zk=pari('(z)->z.zk')(nf)
psi=rt; zeta=u+v*psi; th=1/psi
B=pari.matconcat([pari.nfalgtobasis(nf,pari.lift(psi**i)) for i in range(5)])  # cols: psi^i in nf basis
Binv=pari.matsolve(B,pari.matid(5))   # nf basis vectors -> psi coords
def coords(a): return Binv*pari.nfalgtobasis(nf,pari.lift(a))
MJ=pari.matconcat([coords(zeta*psi*pari.Mod(zk[i],h)) for i in range(5)])
MS=pari.matconcat([coords(zeta*psi*th**j) for j in range(5)])
for name,M in (('J',MJ),('J*=zeta psi Z[theta]',MS)):
    d=pari.denominator(M); H=pari.mathnf(M*d); print(name,'HNF diag',[str(H[i,i]/d) for i in range(5)])
print('[J:J*] =',abs(pari.matdet(MS)/pari.matdet(MJ)), ' index^2 =',idx2)
