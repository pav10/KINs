# fast filter: disc f = (primes < 2^31 found by trial division/rho) * one large cofactor that is PROVEN prime, squarefree
import sys, cypari2, subprocess
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
from fam import Fib
m=int(sys.argv[1]); v,u=Fib(m),Fib(m-1); x=pari('x')
lo=(43*v+99)//100; hi=55*v//100; mid=(lo+hi)//2
for d in range(0,4000):
    for t in (mid+d,mid-d):
        f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
        D=abs(int(pari.poldisc(f)))
        fa=pari.factor(D,2**24)
        ps=[int(p) for p in fa[0]]; es=[int(e) for e in fa[1]]
        if any(e>1 for e in es): continue
        big=[p for p in ps if p>2**24]
        if len(big)!=1: continue
        if pari.ispseudoprime(big[0]):
            print('candidate t',t,flush=True)
            r=subprocess.run(['timeout','600','python3','cert21.py',str(m),str(t)],capture_output=True,text=True)
            print(r.stdout[-600:],flush=True)
            if 'CERTIFICATE (Thms 5.1-5.3 apply): True' in r.stdout: sys.exit(0)
