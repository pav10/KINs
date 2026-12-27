import cypari2, math, sys
pari=cypari2.Pari(); pari.allocatemem(10**9)
def fib(m):
    a,b=0,1
    for _ in range(m): a,b=b,a+b
    return a
y=pari('y')
for m in (11,17):
    v,u=fib(m),fib(m-1)
    E=14*u**3+15*u**2*v+12*u+4*v; kap=13*u**3+16*u**2*v+12*u+4*v
    stats={'sqf_sat':0,'sqf_unsat':0,'nsqf_unsat':0,'nsqf_sat':0}
    for s in range(0,int(sys.argv[1])):
        j=(v+1)//2+v*s; q2=u*u*j; q1=(u+j*E)//v; q0=1-q2-q1; n=v*kap*j
        Fxy=lambda X,Y: n*(X**3-2*X**2*Y+Y**3)+q2*X**2*Y+q1*X*Y**2+q0*Y**3
        h=Fxy(y-1,y); D=pari.poldisc(h); fa=pari.factor(D)
        sqf=all(int(e)==1 for e in fa[1][1:]) if int(fa[0][0])==-1 else all(int(e)==1 for e in fa[1])
        nf=pari.nfinit([h,fa[0]])
        g=pari.Mod(y,h); psi=1-1/g; zeta=u+v*psi; gam=-g/zeta
        c1=pari.nfalgtobasis(nf,pari.lift(gam)); c2=pari.nfalgtobasis(nf,pari.lift(gam*psi))
        c1=[int(t) for t in c1]; c2=[int(t) for t in c2]
        G=0
        for a in range(3):
            for b in range(a+1,3): G=math.gcd(G,c1[a]*c2[b]-c1[b]*c2[a])
        key=('sqf_' if sqf else 'nsqf_')+('sat' if G==1 else 'unsat')
        stats[key]+=1
        if sqf and G!=1: print('COUNTEREXAMPLE',m,s,G)
    print(m,stats)
