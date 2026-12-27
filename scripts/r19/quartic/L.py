import sys, cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    return F
def L(m,c):
    F=fib(m+3); v,u=F[m],F[m-1]; t=c-1; n=v*v*t
    f1=pari(f'y^4+({-2*n})*y^3+({c*n})*y^2+({(n-c)*n*n})*y+({-n**3})')
    D=pari.poldisc(f1); fa=pari.factor(D)
    nf=pari.nfinit([f1,fa[0]]); dK=pari('(z)->z.disc')(nf)
    psi=pari.Mod(pari('y'),f1)/n; zeta=u+v*psi; z=psi**2-psi
    # J basis: zeta psi * zk ; coordinates in (1,psi,z,z psi)
    B=[pari.Mod(1,f1),psi,z,z*psi]
    M=pari.matrix(4,4,[pari.polcoef(pari.lift(b*n**3),e) for e in range(4) for b in [pari.Mod(pari('y'),f1)**0, pari.Mod(pari('y'),f1)**1, pari.Mod(pari('y'),f1)**2, pari.Mod(pari('y'),f1)**3]])
    # M columns: y^k coordinates... simpler: express element via matsolve
    P=pari.matrix(4,4,[pari.polcoef(pari.lift(b),e) for e in range(4) for b in B])
    zk=pari('(z)->z.zk')(nf)
    cols=[]
    for w in zk:
        el=zeta*psi*pari.Mod(w,f1)
        vec=pari.matrix(4,1,[pari.polcoef(pari.lift(el),e) for e in range(4)])
        cols.append(pari.matsolve(P,vec))
    Mj=pari.matconcat(cols)
    H=pari.mathnf(Mj*pari.denominator(Mj))/pari.denominator(Mj)
    disc=int(D); i2=pari(D)/dK
    return v,u,t,n,H,i2, dK, fa
for m,c in [(int(a),int(b)) for a,b in zip(sys.argv[1::2],sys.argv[2::2])]:
    v,u,t,n,H,i2,dK,fa=L(m,c)
    print('m',m,'t',t,'v',v,'u',u,'n',n,'index^2',pari.factor(i2),'dK',pari.factor(dK))
    print(H)
