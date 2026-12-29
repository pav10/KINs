import sys, cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def Fib(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
m=int(sys.argv[1]); v,u=Fib(m),Fib(m-1)
x=pari('x')
lo=-(-43*v//100); hi=55*v//100
for t in range(lo,hi+1):
    f=(x**2-x-1)*(v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1)+x
    if not pari.polisirreducible(f): print(t,'RED'); continue
    g=pari.polrecip(f)  # monic theta poly
    D=pari.poldisc(g); fa=pari.factor(abs(D))
    sq=[(int(p),int(e)) for p,e in zip(fa[0],fa[1]) if e>1]
    if not sq: continue
    dK=pari.nfdisc([g,fa])
    idx=pari.sqrtint(D//dK)
    if idx>1: print(t,'idx',pari.factor(idx),'sqparts',sq, 'gcd v', pari.gcd(idx,v))
