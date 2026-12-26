# Referee's independent certificate: PARI nf on h(y) (y = g), exact charpoly positivity, qfminim enumeration,
# square classes via nfroots. Does not use aud17 or cert18.
import sys, cypari2, math, itertools
pari=cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(300)
def fib(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
m=int(sys.argv[1]); j=int(sys.argv[2]); KR=int(sys.argv[3]) if len(sys.argv)>3 else m//2+2
F=fib(4*m+10); v,u=F[m],F[m-1]
E=14*u**3+15*u**2*v+12*u+4*v; kap=13*u**3+16*u**2*v+12*u+4*v
assert (2*j-1)%v==0 and (u+j*E)%v==0
q2=u*u*j; q1=(u+j*E)//v; q0=1-q2-q1; n=v*kap*j
# F(x,y) = n(x^3-2x^2y+y^3) + q2 x^2 y + q1 x y^2 + q0 y^3 ; h(y)=F(y-1,y)
x,y=pari('x'),pari('y')
Fxy=lambda X,Y: n*(X**3-2*X**2*Y+Y**3)+q2*X**2*Y+q1*X*Y**2+q0*Y**3
h=Fxy(y-1,y); print('h monic:',pari.pollead(h)==1, ' F(-u,v)=',Fxy(pari(-u),pari(v)),' F(1,1)=',Fxy(pari(1),pari(1)))
D=pari.poldisc(h); fa=pari.factor(D)
sqf = all(int(e)==1 for e in fa[1]) and all(bool(pari.isprime(p)) for p in fa[0] if p>1)
print('disc digits',len(str(abs(int(D)))),' D squarefree (proven primes):',sqf, ' irreducible:',bool(pari.polisirreducible(h)))
nf=pari.nfinit([h,fa[0]]); 
print('d_K == D:', nf.nf_get_disc()==D if hasattr(nf,'nf_get_disc') else pari('(z)->z.disc')(nf)==D, ' sign:',pari('(z)->z.sign')(nf))
g=pari.Mod(y,h)
psi=1-1/g; zeta=u+v*psi; gam=-g/zeta
def coords(a): return pari.nfalgtobasis(nf,pari.lift(a))
def isint(a): return all(pari.denominator(c)==1 for c in coords(a))
def tp(a):
    cp=pari.charpoly(a)  # x^3 - c1 x^2 + c2 x - c3
    c=[cp.polcoef(i) for i in range(3,-1,-1)]
    return c[1]<0 and c[2]>0 and c[3]<0
print('gamma, gamma*psi integral:',isint(gam),isint(gam*psi),' gamma tp:',tp(gam), ' N(zeta)=',pari.norm(zeta),' -1/n1=',pari(-1)/(kap*j))
# embeddings
zk=pari('(z)->z.zk')(nf); pari('default(realprecision,400)'); r=pari.polroots(h,precision=1400)
rts=sorted([pari.real(t) for t in r])
def emb(a):
    L=pari.lift(a); return [pari.subst(L,'y',t) for t in rts]
basis=[pari.Mod(pari.subst(b,'y',y),h) for b in zk]   # zk is in terms of y already
res={}
for k in range(-KR,KR+1):
    p=F[2*k-1]+F[2*k]*psi; al=gam*p
    if not tp(al): res[k]='ntp'; continue
    ea=emb(al)
    # Gram of sum_i (sigma_i(b)/sigma_i(al))^2 on basis
    EB=[emb(b) for b in basis]
    G=pari.matrix(3,3,[sum(EB[a][i]*EB[b][i]/ea[i]**2 for i in range(3)) for a in range(3) for b in range(3)])
    U=pari.qflllgram(G); G2=pari.mattranspose(U)*G*U
    sols=pari.qfminim(G2,pari(3)+pari('1e-30'),flag=2)
    cnt=0; bad=[]
    for col in range(len(sols[2])):
        c=U*pari.matrix(3,1,[sols[2][i,col] for i in range(3)]); c=[c[i,0] for i in range(3)]
        b=sum(int(pari.round(c[i]))*basis[i] for i in range(3))
        for bb in (b,-b):
            if tp(bb) and tp(al-bb): bad.append(bb)
    res[k]='indec' if not bad else ('DEC',len(bad)); print(k,len(sols[2]),res[k])
run=[k for k in res if res[k]=='indec']
print('indecomposable k:',run)
lo=0
while lo-1 in run: lo-=1
hi=0
while hi+1 in run: hi+=1
ks=list(range(lo,hi+1)); print('consecutive run',lo,hi,len(ks))
# square classes: nfroots of X^2 - al_k al_l
els={k:pari.lift(gam*(F[2*k-1]+F[2*k]*psi)) for k in ks}
same=[]
for k,l in itertools.combinations(ks,2):
    prod=pari.lift(pari.Mod(els[k]*els[l],h))
    rr=pari.nfroots(nf,x**2-pari.subst(prod,'y',y).subst('y','y'))
    if len(rr)>0: same.append((k,l))
print('pairs in the same square class:',same)
