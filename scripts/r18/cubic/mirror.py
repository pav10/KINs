import cypari2, sys
pari=cypari2.Pari(); pari.allocatemem(10**9)
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
m=int(sys.argv[1]); c=int(sys.argv[2]); F=fib(4*m); v,u=F[m],F[m-1]; n=v*v*(c-1)
f1=pari(f'y^4+({-2*n})*y^3+({c*n})*y^2+({(n-c)*n*n})*y+({-n**3})')
D1=pari.poldisc(f1); fa=pari.factor(abs(D1))
nf=pari.nfinit([f1,fa[0]])
for k in range(1,(m+1)//2):
    pk=pari(f'({F[2*k-1]})+({F[2*k]})*y/{n}'); pmk=pari(f'({F[-2*k-1]})+({F[-2*k]})*y/{n}')
    al=pari.lift(pari.Mod(pk*pmk,f1))
    r=pari.nfroots(nf,pari(f'x^2')-pari.subst(al,'y','y'))
    print(k,'p_k p_-k square in K:',len(r)>0)
