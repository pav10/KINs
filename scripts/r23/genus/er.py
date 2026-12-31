# Test of Theorem E_R: max_{c in Cl K} A_{iota(c)}(Y) <= C (R_K Y/(D sqrt Nd) + sqrt Y) with C = (log)^{O(1)}, uniformly;
# contrast with Lemma E (29e) main term Y/sqrt(D Nd).  Classes via PARI bnfinit (GRH-conditional: consistency check only).
# Outcome that would refute E_R: ratio maxA/B_R growing like sqrt(D)/R_K on Richaud-Degert fields (R_K ~ log D) at Y >= D^2.
import cypari2, sys, math, bisect
pari=cypari2.Pari(); pari.allocatemem(4*10**9)
def run(D,x0,y0,Ymax):
    assert x0 > 0 and x0*x0 - D*y0*y0 > 0, "delta = x0 + y0*sqrt(D) must be totally positive"
    pol=pari('t^4+%d*t^2+%d'%(2*x0,x0*x0-D*y0*y0))
    bnf=pari.bnfinit(pol,1); cyc=[int(c) for c in bnf.bnf_get_cyc()]; h=int(bnf.bnf_get_no())
    dE=abs(int(pari.nfdisc(pol))); dK=abs(int(pari.nfdisc(pari('y^2-%d'%D)))); Nd=dE//(dK*dK)
    bnfK=pari.bnfinit(pari('y^2-%d'%D),1); RK=float(bnfK.bnf_get_reg()); hK=int(bnfK.bnf_get_no())
    z0=tuple(0 for _ in cyc)
    def add(a,b): return tuple((x+y)%c for x,y,c in zip(a,b,cyc))
    def cls(I): return tuple(int(a) for a in pari.bnfisprincipal(bnf,I,0))
    ext={z0}
    for g in bnfK.bnf_get_gen():
        a,b=pari.idealtwoelt(bnfK,g)
        bb=pari.subst(pari.lift(pari.nfbasistoalg(bnfK,b)),'y',pari('-(t^2+%d)/%d'%(x0,y0)))
        c=cls(pari.idealhnf(bnf,a,bb)); new=set(ext)
        for e in ext:
            zz=e
            for _ in range(hK): zz=add(zz,c); new.add(zz)
        ext=new
    primes=[]
    for p in pari.primes(pari.primepi(Ymax)):
        p=int(p)
        for P in pari.idealprimedec(bnf,p):
            q=p**int(P[3])
            if q<=Ymax: primes.append((q,cls(P)))
    primes.sort()
    cnt={}; stack=[(1,z0,0)]
    while stack:
        n,c,i=stack.pop()
        if c in ext: cnt.setdefault(c,[]).append(n)
        for j in range(i,len(primes)):
            q,pc=primes[j]
            if n*q>Ymax: break
            stack.append((n*q,add(c,pc),j))
    for c in cnt: cnt[c].sort()
    A=lambda c,Y: bisect.bisect_left(cnt.get(c,[]),Y)
    grid=sorted(set(g for g in [D, int(D**1.5), D*D, Ymax//10, Ymax] if 1<=g<=Ymax))
    rows=[]
    for Y in grid:
        a=max(A(c,Y) for c in ext); BR=RK*Y/(D*math.sqrt(Nd))+math.sqrt(Y); BE=Y/math.sqrt(D*Nd)+math.sqrt(Y)
        rows.append((Y,a,round(a/BR,2),round(a/BE,2)))
    print('D=%d hK=%d RK=%.2f sqrtD/RK=%.1f Nd=%d hE=%d |ext|=%d'%(D,hK,RK,math.sqrt(D)/RK,Nd,h,len(ext)),
          ' (Y, maxA, A/B_R, A/B_E):',rows); sys.stdout.flush()
if __name__=='__main__':
    Ymax=int(sys.argv[1]); fields=[tuple(map(int,f.split(','))) for f in sys.argv[2:]]
    for D,x0,y0 in fields: run(D,x0,y0,Ymax)
