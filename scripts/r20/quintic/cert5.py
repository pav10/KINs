# Quintic certificate: f=(x^2-x-1)B+x, B=b3x^3+b2x^2+b1x-1; zeta=u+v psi, gamma=1/(zeta psi), G=gamma(I+psi X).
# Complete enumeration of b in O_K with 0<<b<<gamma p_k (qfminim on sum (b_i/a_i)^2 <= 5), exact tp checks via charpoly.
import sys, cypari2, itertools
pari=cypari2.Pari(); pari.allocatemem(2*10**9); pari('default(realprecision,300)')
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
m,b3,b2,b1,KR=map(int,sys.argv[1:6]); d=5
F=fib(4*m+10); v,u=F[m],F[m-1]
x=pari('x'); B=b3*x**3+b2*x**2+b1*x-1; f=(x**2-x-1)*B+x
lead=b3; assert pari.polcoef(f,5)==lead
print('F(-u,v)=',pari.substvec(pari.polrecip(f)*0+f,['x'],[pari(-u)/v])*v**5, 'v=',v)
y=pari('y'); g=pari.substpol(pari.subst(f,'x',y/lead),'y',y)*lead**4   # monic poly of lead*psi
g=pari.subst(g,'x',y); assert pari.pollead(g)==1
D=pari.poldisc(g); fa=pari.factor(D)
assert all(bool(pari.isprime(p)) for p in fa[0] if abs(p)>1), 'unproven factor'
nf=pari.nfinit([g,fa[0]]); dK=pari('(z)->z.disc')(nf)
print('sign',pari('(z)->z.sign')(nf),' d_K',dK,' log d_K %.2f'%float(pari.log(abs(dK))),' factor d_K',pari.factor(dK))
psi=pari.Mod(y,g)/lead; zeta=u+v*psi; gam=1/(zeta*psi)
def isint(a): return all(pari.denominator(q)==1 for q in pari.nfalgtobasis(nf,pari.lift(a)))
def tp(a):
    cp=pari.charpoly(a); co=[cp.polcoef(i) for i in range(d,-1,-1)]
    return all(co[i]*(-1)**i>0 for i in range(d+1))
print('gamma,gamma psi integral',isint(gam),isint(gam*psi),' gamma tp',tp(gam))
zk=pari('(z)->z.zk')(nf); basis=[pari.Mod(b,g) for b in zk]
rts=sorted([pari.real(r) for r in pari.polroots(g,precision=1200)])
print('psi_i',[float(r/lead) for r in rts])
def emb(a):
    L=pari.lift(a); return [pari.subst(L,'y',r) for r in rts]
EB=[emb(b) for b in basis]
res={}
for k in range(-KR,KR+1):
    al=gam*(F[2*k-1]+F[2*k]*psi)
    if not tp(al): res[k]='ntp'; continue
    ea=emb(al)
    G=pari.matrix(d,d,[sum(EB[a][i]*EB[b][i]/ea[i]**2 for i in range(d)) for a in range(d) for b in range(d)])
    U=pari.qflllgram(G); G2=pari.mattranspose(U)*G*U
    try: S=pari.qfminim(G2,pari(d)+pari("1e-30"),200000,flag=2)
    except Exception as e: res[k]="ovf"; print(k,"ovf"); continue
    if len(S[2])>=200000: res[k]="trunc"; print(k,"trunc"); continue
    bad=0
    for col in range(len(S[2])):
        cv=U*pari.matrix(d,1,[S[2][i,col] for i in range(d)])
        b=sum(int(pari.round(cv[i,0]))*basis[i] for i in range(d))
        for bb in (b,-b):
            if tp(bb) and tp(al-bb): bad+=1
    res[k]='indec' if bad==0 else 'DEC'
run=[k for k in res if res[k]=='indec']; lo=0
while lo-1 in run: lo-=1
hi=0
while hi+1 in run: hi+=1
print('run',lo,hi,hi-lo+1, {k:res[k] for k in res if k<lo or k>hi})
ks=range(lo,hi+1); els={k:pari.lift(gam*(F[2*k-1]+F[2*k]*psi)) for k in ks}
same=[(k,l) for k,l in itertools.combinations(ks,2) if len(pari.nfroots(nf,x**2-pari.subst(pari.lift(pari.Mod(els[k]*els[l],g)),'y',y)))>0]
print('same-class pairs',same, ' distinct classes',len(ks)-0 if not same else 'see pairs')
