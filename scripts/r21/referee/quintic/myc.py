# auditor's independent certificate for the quintic family at (m,t)
import sys, cypari2, itertools
pari=cypari2.Pari(); pari.allocatemem(4*10**9); pari.set_real_precision(200)
def Fib(n):
    if n<0: return (-1)**((-n)+1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
m,t=int(sys.argv[1]),int(sys.argv[2]); v,u=Fib(m),Fib(m-1)
print('window',43*v<=100*t<=55*v)
x=pari('x'); f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
print('irred',pari.polisirreducible(f),'sturm',pari.polsturm(f))
a0=v*v
g=pari.substpol(f*a0**4,'x',x/a0)   # monic in y = a0 psi
g=pari.simplify(g); assert pari.pollead(g)==1 and pari.denominator(pari.content(g))==1
D=pari.poldisc(f); fa=pari.factor(abs(D)); pr=[int(p) for p in fa[0]]
print('disc f prime-proven',all(pari.isprime(p) for p in pr),'squarefree',all(int(e)==1 for e in fa[1]))
plist=sorted(set(pr+[int(p) for p in pari.factor(v)[0]]))
nf=pari.nfinit([g,pari.vector(len(plist),plist)])
print('nfcertify',pari.nfcertify(nf))
dK=pari('(z)->z.disc')(nf); print('d_K == disc f:',dK==D, ' sign',pari('(z)->z.sign')(nf))
zk=pari('(z)->z.zk')(nf)   # basis in y
y=pari.Mod(x,g); psi=y/a0; zeta=u+v*psi
# J = zeta psi O_K, power-basis (psi) coordinates
cols=[]
for w in zk:
    e=pari.lift(zeta*psi*pari.subst(w,'x',y))   # poly in x=y
    e=pari.substpol(e,'x',a0*x)                  # in terms of psi
    cols.append([pari.polcoef(e,i) for i in range(5)])
M=pari.matrix(5,5,[cols[j][i] for i in range(5) for j in range(5)])
print('J integral coords',pari.denominator(M)==1)
H=pari.mathnf(M); print('J HNF diag',[int(H[i,i]) for i in range(5)]==[1,1,v,v*v,v*v])
# HNF orientation: PARI mathnf is upper triangular; column j pivot at row j -> row i coordinate (psi^i): good orientation
print('upper triangular', all(H[i,j]==0 for i in range(5) for j in range(i)))
r=sorted([pari.real(z) for z in pari.polroots(f)])
lam=(1+pari.sqrt(5))/2; lamp=-1/lam
L4=sum(1/abs(pari.prod if False else 1) for _ in [])
def w(i,idx):
    p=1
    for j in idx:
        if j!=i: p*=(r[i]-r[j])
    return p
L4=sum(1/abs(w(i,range(5))) for i in range(5)); L3=sum(1/abs(w(i,[0,2,3,4])) for i in [0,2,3,4])
sp=max((r[c]-r[0])*(r[4]-r[c]) for c in (2,3))
eta=1/(v*(pari.sqrt(5)*v-1)); d1=r[0]-lamp; d5=lam-r[4]
print('psi1<x0',r[0]< -pari(u)/v, 'psi2..5>0',r[1]>0, 'd1,d5 in (0,eta)',0<d1<eta,0<d5<eta,'spread outer>2',r[4]-r[0]>2)
K=0
while lam**(4*(K+1))*3.6<=v*v: K+=1
S=lam**(2*K)
print('K',K,'S/v',float(S/v),' |z4|<v^2',S*L4<v*v,' |z3|<v^2',S*L3<v*v,' |z2|<v',S/sp<v, ' (R)',lam**(4*K)<1/(8*eta))
print('L4 %.2f L3 %.2f sp %.4f'%(float(L4),float(L3),float(sp)))
# square classes via PARI norms of gamma p_k
gam=1/(zeta*psi)
Nk={k:pari.norm(gam*(Fib(2*k-1)+Fib(2*k)*psi)) for k in range(-K,K+1)}
print('norms positive rational',all(pari.denominator(n)==1 and n>0 for n in Nk.values()))
bad=[(k,l) for k,l in itertools.combinations(range(-K,K+1),2) if pari.issquare(Nk[k]*Nk[l])]
print('square-norm pairs',bad,' => N2 >=',2*K+1-len(bad))
