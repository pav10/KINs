# independent quintic certificate: exact rational trace-form Gram + own exact Fincke-Pohst (Fractions)
import sys, cypari2, itertools
from fractions import Fraction as Fr
pari=cypari2.Pari(); pari.allocatemem(4*10**9)
m,b3,b2,b1,KR=map(int,sys.argv[1:6])
def F(n):
    a,b=0,1
    if n>=0:
        for _ in range(n): a,b=b,a+b
        return a
    return (1 if (n+1)%2==0 else -1)*F(-n)
v,u=F(m),F(m-1); assert v*v-u*v-u*u==1
x=pari('x'); f=(x**2-x-1)*(b3*x**3+b2*x**2+b1*x-1)+x
print('f=',f); print('polsturm (real roots) =',pari.polsturm(f), ' irreducible',pari.polisirreducible(f))
Fh=lambda X,Y: sum(int(pari.polcoef(f,i))*X**i*Y**(5-i) for i in range(6))
print('F(-u,v)==v', Fh(-u,v)==v, ' (*)', -(b3//v)*u*u+b2*u-b1*v==(u+v)-v**3, b3%v==0)
# defining poly: use polredbest to get a DIFFERENT model than cert5
P=pari.polredbest(f,1); h=pari.subst(P[0],'x','y'); rt=pari.subst(pari.lift(P[1]),'x','y')       # rt: Mod(expr in x, h) = image of root of f
D=pari.poldisc(h); fa=pari.factor(abs(D))
assert all(bool(pari.isprime(p)) for p in fa[0]), 'unproven factor'
nf=pari.nfinit([h,fa[0]]); print('nfcertify:',pari.nfcertify(nf))
dK=pari('(z)->z.disc')(nf); print('sign',pari('(z)->z.sign')(nf),'d_K=',pari.factor(dK),'log %.2f'%float(pari.log(abs(dK))))
psi=rt
def mod(a): return pari.Mod(a,h)
psi=mod(psi); assert pari.subst(f,'x',psi)==0
zeta=u+v*psi; gam=1/(zeta*psi)
def isint(a): return all(pari.denominator(q)==1 for q in pari.nfalgtobasis(nf,pari.lift(a)))
def tp(a):
    if a==0: return False
    cp=pari.charpoly(a); co=[Fr(str(pari.polcoef(cp,i))) for i in range(5,-1,-1)]
    return all(co[i]*(-1)**i>0 for i in range(6))
print('1/psi,1/zeta,gamma,gamma*psi integral:',isint(1/psi),isint(1/zeta),isint(gam),isint(gam*psi))
print('gamma>>0',tp(gam),' 1+psi-psi^2>>0',tp(1+psi-psi**2),' detG>>0',tp(gam**2*(1+psi-psi**2)))
zk=[mod(w) for w in pari.nfbasis([h,fa[0]])]
from pari_fp import fp_enum
res={}; vals={}
for k in range(-KR,KR+1):
    a=gam*(F(2*k-1)+F(2*k)*psi); vals[k]=a
    if not tp(a): res[k]='ntp'; continue
    ia2=1/(a*a)
    G=[[Fr(str(pari.trace(zk[i]*zk[j]*ia2))) for j in range(5)] for i in range(5)]
    Gp=pari.matrix(5,5,[pari(str(G[i][j])) for i in range(5) for j in range(5)])
    U=pari.qflllgram(Gp); assert abs(pari.matdet(U))==1
    U=[[int(U[i,j]) for j in range(5)] for i in range(5)]
    G2=[[sum(U[r][i]*G[r][s]*U[s][j] for r in range(5) for s in range(5)) for j in range(5)] for i in range(5)]
    vecs=[[sum(U[i][j]*w[j] for j in range(5)) for i in range(5)] for w in fp_enum(G2,Fr(5))]
    bad=0
    for c in vecs:
        b=sum(c[i]*zk[i] for i in range(5))
        for bb in (b,-b):
            if tp(bb) and tp(a-bb): bad+=1
    res[k]=('indec' if bad==0 else 'DEC',len(vecs),int(pari.norm(a)))
    print(k,res[k],flush=True)
ks=[k for k in res if res[k]!='ntp' and res[k][0]=='indec']
print('indecomposable k:',ks)
same=[]
for k,l in itertools.combinations(ks,2):
    n=pari.norm(vals[k]*vals[l])
    if pari.issquare(n):
        pr=vals[k]*vals[l]
        if pari.nfroots(nf,x**2-pari.lift(pr))!=[]: same.append((k,l))
        else: pass
print('same-class pairs:',same,' #ks',len(ks))
