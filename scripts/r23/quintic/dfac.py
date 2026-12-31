import sys, cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def Fib(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
for m in map(int,sys.argv[1:]):
    v,u=Fib(m),Fib(m-1)
    f=pari(f"(x^2-x-1)*({v}^2*x^3-({u}^2+{v}*t)*x^2+({u}^2-{u}*t)*x-1)+x")
    D=pari.poldisc(f,'x')
    print('m',m,'deg_t',pari.poldegree(D,'t'),'content',pari.factor(pari.content(D)))
    print(' lead', pari.factor(pari.pollead(D,'t')))
    print(' factors over Q:', [(pari.poldegree(F,'t')) for F in pari.factor(D)[0]])
    Dp=D/pari.content(D)
    print(' disc_t(D) bits', len(str(abs(pari.poldisc(Dp,'t')))))
