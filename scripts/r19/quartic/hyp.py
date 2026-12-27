# check: under t=1 mod 4v, 5 not| t, t,A,B,C squarefree  => d_K = t A^2 B^2 C and J = Z+Zpsi+Z v z+Z n z psi
import sys, cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    return F
def sqf(x): return bool(pari.issquarefree(x))
def hyp(m,t):
    F=fib(m+3); v=F[m]
    A=(v-1)**2*t+1; B=(v+1)**2*t+1; L=F[m-1]*2+v; C=L*L*t-20
    return t%(4*v)==1 and t%5!=0 and all(sqf(x) for x in (t,A,B,C)), (A,B,C)
def check(m,t):
    F=fib(m+3); v,u=F[m],F[m-1]; n=v*v*t; c=t+1
    ok,(A,B,C)=hyp(m,t)
    y=pari('y'); f1=y**4-2*n*y**3+c*n*y**2+(n-c)*n**2*y-n**3
    D=pari.poldisc(f1); fa=pari.factor(D); assert all(bool(pari.isprime(p)) for p in fa[0] if abs(p)>1)
    nf=pari.nfinit([f1,fa[0]]); dK=int(pari('(z)->z.disc')(nf))
    psi=pari.Mod(y,f1)/n; zeta=u+v*psi; z=psi**2-psi
    Jp=[pari.Mod(1,f1),psi,v*z,n*z*psi]
    P=pari.matrix(4,4,[pari.polcoef(pari.lift(b),e) for e in range(4) for b in Jp])
    zk=pari('(z)->z.zk')(nf)
    cols=[pari.matsolve(P,pari.matrix(4,1,[pari.polcoef(pari.lift(zeta*psi*pari.Mod(w,f1)),e) for e in range(4)])) for w in zk]
    M=pari.matconcat(cols)
    integral=all(pari.denominator(M[i,j])==1 for i in range(4) for j in range(4))
    detM=abs(pari.matdet(M))
    print(f'm={m} t={t} hyp={ok} dK==tA^2B^2C: {dK==t*A*A*B*B*C}  J in J\': {integral} [J\':J]^-1 det={detM}',flush=True)
for m in map(int,sys.argv[1:]):
    F=fib(m+3); v=F[m]; cnt=0; t=1
    while cnt<3:
        ok,_=hyp(m,t)
        if ok: check(m,t); cnt+=1
        t+=4*v
    # also a non-hypothesis case
    check(m,1+4*v*7) if not hyp(m,1+4*v*7)[0] else None
