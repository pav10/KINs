import sys, cypari2, itertools
pari=cypari2.Pari(); pari.allocatemem(2*10**9); pari('default(realprecision,400)')
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
m=int(sys.argv[1]); c=int(sys.argv[2]); KR=int(sys.argv[3])
F=fib(4*m+10); v,u=F[m],F[m-1]; t=c-1; n=v*v*t
y=pari('y'); x=pari('x')
f1=y**4-2*n*y**3+c*n*y**2+(n-c)*n**2*y-n**3
D=pari.poldisc(f1); fa=pari.factor(D)
assert all(bool(pari.isprime(p)) for p in fa[0] if abs(p)>1)
nf=pari.nfinit([f1,fa[0]]); dK=pari('(z)->z.disc')(nf)
print('sign',pari('(z)->z.sign')(nf),' log d_K',float(pari.log(abs(dK))))
psi=pari.Mod(y,f1)/n; zeta=u+v*psi; gam=1/(zeta*psi)
def isint(a): return all(pari.denominator(q)==1 for q in pari.nfalgtobasis(nf,pari.lift(a)))
def tp(a):
    cp=pari.charpoly(a); co=[cp.polcoef(i) for i in range(4,-1,-1)]
    return all(co[i]*(-1)**i>0 for i in range(5))
print('gamma, gamma psi integral',isint(gam),isint(gam*psi),' gamma tp',tp(gam))
zk=pari('(z)->z.zk')(nf); basis=[pari.Mod(b,f1) for b in zk]
rts=sorted([pari.real(r) for r in pari.polroots(f1,precision=1400)])
def emb(a):
    L=pari.lift(a); return [pari.subst(L,'y',r) for r in rts]
EB=[emb(b) for b in basis]
res={}
for k in range(-KR,KR+1):
    al=gam*(F[2*k-1]+F[2*k]*psi)
    if not tp(al): res[k]='ntp'; continue
    ea=emb(al)
    G=pari.matrix(4,4,[sum(EB[a][i]*EB[b][i]/ea[i]**2 for i in range(4)) for a in range(4) for b in range(4)])
    U=pari.qflllgram(G); G2=pari.mattranspose(U)*G*U
    S=pari.qfminim(G2,pari(4)+pari('1e-30'),flag=2)
    bad=0
    for col in range(len(S[2])):
        cv=U*pari.matrix(4,1,[S[2][i,col] for i in range(4)])
        b=sum(int(pari.round(cv[i,0]))*basis[i] for i in range(4))
        for bb in (b,-b):
            if tp(bb) and tp(al-bb): bad+=1
    res[k]='indec' if bad==0 else 'DEC'
run=[k for k in res if res[k]=='indec']; lo=0
while lo-1 in run: lo-=1
hi=0
while hi+1 in run: hi+=1
print('run',lo,hi,hi-lo+1, {k:res[k] for k in res if k<lo or k>hi})
ks=range(lo,hi+1); els={k:pari.lift(gam*(F[2*k-1]+F[2*k]*psi)) for k in ks}
same=[(k,l) for k,l in itertools.combinations(ks,2) if len(pari.nfroots(nf,x**2-pari.lift(pari.Mod(els[k]*els[l],f1))))>0]
print('same-class pairs',same)
