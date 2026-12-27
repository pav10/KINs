# R21/Q5 certificate for the quintic family f = (x^2-x-1)(v^2x^3-(u^2+vt)x^2+(u^2-ut)x-1)+x
# Checks exactly: window, F(-u,v)=v, irreducibility, 5 real roots, disc f = d_K (proven prime factorisation,
# squarefree => R_F = O_K), HNF shape of J* = zeta psi R_F, run length K from (R) (conservative, via Lucas numbers),
# pairwise norm test for square classes.  Usage: python3 cert21.py m t [factor_seconds]
import sys, cypari2, itertools
pari=cypari2.Pari(); pari.allocatemem(4*10**9)
def Fib(n):
    if n<0: return (1 if (-n)%2==1 else -1)*Fib(-n)
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
def Luc(n): return Fib(n-1)+Fib(n+1)
m,t=int(sys.argv[1]),int(sys.argv[2]); v,u=Fib(m),Fib(m-1)
assert m%2==1 and m>=11 and 43*v<=100*t<=55*v, 'outside proved window'
x=pari('x'); f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
co=[int(pari.polcoef(f,i)) for i in range(6)]
F=lambda X,Y: sum(co[i]*X**i*Y**(5-i) for i in range(6))
print('m',m,'t',t,'v',v,' F(-u,v)==v:',F(-u,v)==v)
print('irreducible:',bool(pari.polisirreducible(f)),' real roots:',int(pari.polsturm(f)))
D=pari.poldisc(f)
if len(sys.argv)>3: pari.default('factor_add_primes',0)
fa=pari.factor(D)
primes=[int(p) for p in fa[0]]; exps=[int(e) for e in fa[1]]
proven=all(bool(pari.isprime(p)) for p in primes if p>1)
sqf=all(e==1 for p,e in zip(primes,exps) if p>1)
print('disc f digits',len(str(abs(int(D)))),' proven factorisation:',proven,' squarefree:',sqf, ' factors:',[(p,e) for p,e in zip(primes,exps) if e>1 or p<10**6])
# HNF shape of J* = zeta psi R_F (power-basis coordinates)
a=[pari.polcoef(f,5-i) for i in range(6)]
om=[pari(1)]+[sum(a[j]*x**(k-j) for j in range(k)) for k in range(1,5)]
psi=pari.Mod(x,f); zeta=u+v*psi
Jb=[pari.lift(zeta*psi*w) for w in om]
M=pari.matrix(5,5,[pari.polcoef(Jb[j],i) for i in range(5) for j in range(5)])
H=pari.mathnf(M)
print('J* integral:',pari.denominator(M)==1,' HNF diagonal:',[int(H[i,i]) for i in range(5)],'== (1,1,v,v^2,v^2):',[int(H[i,i]) for i in range(5)]==[1,1,v,v*v,v*v])
# run length: lam^{4K} < L_{4K} <= v^2/3.6
K=0
while 36*Luc(4*(K+1))<=10*v*v: K+=1
print('K =',K,' run |k|<=K, 2K+1 =',2*K+1, ' (m-4 =',m-4,')')
Nk={k:abs(F(-Fib(2*k-1),Fib(2*k))) for k in range(-K,K+1)}
bad=[(k,l) for k,l in itertools.combinations(range(-K,K+1),2) if pari.issquare(Nk[k]*Nk[l])]
dK_ok=sqf
if proven and not sqf:
    dK_ok = pari.nfdisc([f,pari.vector(len(primes),[p for p in primes if p>1])])==D
print('R_F = O_K (nfdisc == disc f):',dK_ok)
print('pairs failing norm test:',bad)
ok=(F(-u,v)==v and bool(pari.polisirreducible(f)) and proven and dK_ok and [int(H[i,i]) for i in range(5)]==[1,1,v,v*v,v*v])
print('CERTIFICATE (Thms 5.1-5.3 apply):',ok,' => N_2(K) >=', (2*K+1-len(bad)) if ok else None, ' log d_K = %.1f'%float(pari.log(abs(D))))
