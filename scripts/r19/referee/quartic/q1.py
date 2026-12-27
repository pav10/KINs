import cypari2, sys, random
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    return F
def run(m,t):
    F=fib(m+3); v,u=F[m],F[m-1]; n=v*v*t; c=t+1
    A=(v-1)**2*t+1; B=(v+1)**2*t+1; C=(5*v*v-4)*t-20
    y=pari('y'); f1=y**4-2*n*y**3+c*n*y**2+(n-c)*n**2*y-n**3
    if not pari.polisirreducible(f1): return print(m,t,'reducible')
    fa=pari.factor(pari.poldisc(f1)); assert all(bool(pari.isprime(p)) for p in fa[0] if abs(p)>1)
    nf=pari.nfinit([f1,fa[0]]); dK=int(pari('(z)->z.disc')(nf))
    # own index computation: J' basis vs J = zeta psi O_K via determinants in power basis of psi
    psi=pari.Mod(y,f1)/n; zeta=u+v*psi; z=psi**2-psi
    Jp=[pari.Mod(1,f1),psi,v*z,n*z*psi]
    co=lambda a:[pari.polcoef(pari.lift(a),e) for e in range(4)]
    P=pari.matrix(4,4,[x for b in Jp for x in co(b)]).mattranspose()
    zk=pari('(z)->z.zk')(nf)
    Jb=pari.matrix(4,4,[x for w in zk for x in co(zeta*psi*pari.Mod(w,f1))]).mattranspose()
    Mx=pari.matsolve(Jb,P)   # J' in J-coordinates
    integ=all(pari.denominator(Mx[i,j])==1 for i in range(4) for j in range(4))
    idx=abs(int(pari.matdet(Mx)))
    sqfAB=bool(pari.issquarefree(A*B))
    ok1= integ and idx**2*dK==t*A*A*B*B*C
    ok2= (not sqfAB) or (t*C)%(idx**2)==0
    print(f'm={m} t={t}: J\'<=J {integ} idx={idx} idx^2*dK==tA2B2C {idx**2*dK==t*A*A*B*B*C} ABsqf={sqfAB} idx^2|tC {ok2} tCsqf={bool(pari.issquarefree(t*C))}',flush=True)
    return ok1 and ok2
random.seed(1)
allok=True
for m in (5,7,11,13,17,23):
    for t in [1,2,3,4,5,6]+[random.randint(7,3000) for _ in range(6)]:
        r=run(m,t); allok = allok and (r is not False)
print('ALL OK',allok)
