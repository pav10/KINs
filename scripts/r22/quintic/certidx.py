# Certificate for Theorem 4' (layer lemma with index): m t ; uses monic theta = 1/psi model, g = polrecip(f)
import sys, itertools, cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(120)
def Fib(n):
    if n<0: return (-1)**((-n)+1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
m,t=int(sys.argv[1]),int(sys.argv[2]); v,u=Fib(m),Fib(m-1)
x=pari('x'); f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
print('m',m,'v',v,'t',t,'window',43*v<=100*t<=55*v,'irred',pari.polisirreducible(f),'sturm',pari.polsturm(f))
g=pari.polrecip(f); assert pari.pollead(g)==1   # theta = 1/psi, monic, Z[theta] = R_F
D=pari.poldisc(g); assert D==pari.poldisc(f)
fa=pari.factor(abs(D)); pr=[int(p) for p in fa[0]]
print('disc factors proven prime',all(pari.isprime(p) for p in pr))
nf=pari.nfinit([g,fa]); print('nfcertify',pari.nfcertify(nf))
dK=pari('(z)->z.disc')(nf); idx=int(pari.sqrtint(D//dK)); assert idx*idx*dK==D
fi=pari.factor(idx) if idx>1 else None
cubefree=idx==1 or all(int(e)<=2 for e in fi[1])
print('index [O_K:Z[theta]] =',idx, fi, ' cube-free',cubefree,' 37*idx<=v',37*idx<=v, ' gcd(idx,v)',pari.gcd(idx,v))
zk=pari('(z)->z.zk')(nf); th=pari.Mod(x,g); psi=1/th; zeta=u+v*psi
cols=[]
for w in zk:
    e=zeta*psi*pari.subst(w,'x',th)          # element of K
    # power basis in psi: solve e = sum c_i psi^i
    P=[pari.lift(psi**i) for i in range(5)]
    M=pari.matrix(5,5,[pari.polcoef(P[j],i) for i in range(5) for j in range(5)])
    vec=pari.matsolve(M,pari.vector(5,[pari.polcoef(pari.lift(e),i) for i in range(5)]).mattranspose())
    cols.append([vec[i,0] for i in range(5)])
MJ=pari.matrix(5,5,[cols[j][i] for i in range(5) for j in range(5)])
den=pari.denominator(MJ); H=pari.mathnf(MJ*den)
print('J = zeta psi O_K: denominator',den,' HNF diag/den',[str(H[i,i]/den) for i in range(5)])
r=sorted([pari.real(z) for z in pari.polroots(f)])
lam=(1+pari.sqrt(5))/2
def w(i,idx):
    p=1
    for j in idx:
        if j!=i: p*=(r[i]-r[j])
    return p
L4=sum(1/abs(w(i,range(5))) for i in range(5)); L3=sum(1/abs(w(i,[0,2,3,4])) for i in [0,2,3,4])
sp=max((r[c]-r[0])*(r[4]-r[c]) for c in (2,3))
K=0
while lam**(4*(K+1))*3.6<=v*v: K+=1
S=lam**(2*K)
print('K',K,' S*L4 < v^2/idx',S*L4<v*v/idx,' S*L3 < v^2/idx',S*L3<v*v/idx,' S/sp<v',S/sp<v)
gam=1/(zeta*psi)
Nk={k:pari.norm(gam*(Fib(2*k-1)+Fib(2*k)*psi)) for k in range(-K,K+1)}
bad=[(k,l) for k,l in itertools.combinations(range(-K,K+1),2) if pari.issquare(Nk[k]*Nk[l])]
print('square-norm pairs',bad,' => N_2 >=',2*K+1-len(bad))
