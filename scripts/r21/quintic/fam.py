import cypari2,sys
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def Fib(n):
    a,b=0,1
    for _ in range(n): a,b=b,a+b
    return a
def fam(m,t):
    v,u=Fib(m),Fib(m-1)
    x=pari('x')
    B=v*v*x**3-(u*u+v*t)*x**2+(u*u-u*t)*x-1
    return (x**2-x-1)*B+x,u,v
if __name__=='__main__':
    m=int(sys.argv[1])
    v=Fib(m)
    for t in range(int(0.43*v)+1,int(0.55*v)+1):
        f,u,_=fam(m,t)
        D=pari.poldisc(f)
        fa=pari.factor(D,10**6)
        print(t,pari.polsturm(f),pari.polisirreducible(f),fa)
        if t>int(0.43*v)+5: break
