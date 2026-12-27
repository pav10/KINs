# Referee test of Lemma E: max_{c in Cl K} A_{iota(c)}(Y) vs B(Y)=Y/sqrt(D Nd)+sqrt(Y)+1, Y up to Ymax (>= D^2 where feasible),
# and the true per-class main term (2pi)^2 R_E Y/(w sqrt d_E).  Also Lemma CS: A_C(X)^2 vs A_{iota(Nm C)}(X^2) for all C.
import cypari2, sys, math, bisect
pari=cypari2.Pari(); pari.allocatemem(6*10**9)
def run(D,x0,y0,Ymax):
    pol=pari('t^4+%d*t^2+%d'%(2*x0,x0*x0-D*y0*y0))
    bnf=pari.bnfinit(pol,1); cyc=[int(c) for c in bnf.bnf_get_cyc()]; h=int(bnf.bnf_get_no())
    dE=abs(int(pari.nfdisc(pol))); Nd=dE//(16*D*D); R=float(bnf.bnf_get_reg()); w=int(bnf[7][3][0])
    z0=tuple(0 for _ in cyc)
    def add(a,b): return tuple((x+y)%c for x,y,c in zip(a,b,cyc))
    def cls(I): return tuple(int(a) for a in pari.bnfisprincipal(bnf,I,0))
    bnfK=pari.bnfinit(pari('y^2-%d'%D),1); ext={z0}
    for g in bnfK.bnf_get_gen():
        a,b=pari.idealtwoelt(bnfK,g)
        bb=pari.subst(pari.lift(pari.nfbasistoalg(bnfK,b)),'y',pari('-(t^2+%d)/%d'%(x0,y0)))
        c=cls(pari.idealhnf(bnf,a,bb)); new=set(ext)
        for e in ext:
            zz=e
            for _ in range(h): zz=add(zz,c); new.add(zz)
        ext=new
    # primes and classes; conj action on classes
    sig=pari('-t'); primes=[]
    for p in pari.primes(pari.primepi(Ymax)):
        p=int(p)
        for P in pari.idealprimedec(bnf,p):
            q=int(p)**int(P[3])
            if q<=Ymax: primes.append((q,cls(P),P))
    primes.sort(key=lambda x:x[0])
    grid=sorted(set([int(Ymax*f) for f in (0.001,0.003,0.01,0.03,0.1,0.3,1.0)]+[D,D*D] ))
    grid=[g for g in grid if 1<=g<=Ymax]
    cnt={}  # class -> list of norms
    sys.setrecursionlimit(10000)
    stack=[(1,z0,0)]
    while stack:
        n,c,i=stack.pop()
        cnt.setdefault(c,[]).append(n)
        for j in range(i,len(primes)):
            q,pc,_=primes[j]
            if n*q>Ymax: break
            stack.append((n*q,add(c,pc),j))   # multisets of primes (j>=i allows repeats)
    for c in cnt: cnt[c].sort()
    def A(c,Y): return bisect.bisect_left(cnt.get(c,[]),Y)
    out=[]
    for Y in grid:
        a=max(A(c,Y) for c in ext); B=Y/math.sqrt(D*Nd)+math.sqrt(Y)+1; main=(2*math.pi)**2*R*Y/(w*math.sqrt(dE))
        out.append((Y,a,round(a/B,2),round(main,1)))
    # Lemma CS on X = sqrt(Ymax): need conj classes
    conj={}
    for q,pc,P in primes[:60]: conj[pc]=cls(pari.nfgaloisapply(bnf,sig,P))
    X=int(math.isqrt(Ymax)); worstCS=0
    allc=set(cnt)
    for c in allc:
        aC=A(c,X)
        if aC==0: continue
        # C conj(C) = iota(Nm C): find class of B*conj(B) for a B in C with N<X  -> use the ideal count over all ext classes max (upper)
        worstCS=max(worstCS, aC*aC/max(A(e,X*X) for e in ext))
    print('D',D,'delta',(x0,y0),'Ndelta',x0*x0-D*y0*y0,'Nd',Nd,'h_E',h,'|ext|',len(ext),'R_E',round(R,2),'w',w,
          '\n   (Y, maxA_iota, A/B, mainterm):',out,'\n   max_C A_C(X)^2/max_ext A(X^2), X=%d:'%X,round(worstCS,3)); sys.stdout.flush()
for args in [(23,5,1,200000),(23,100,1,200000),(23,7,1,200000),(167,13,1,200000),(167,200,3,200000),(359,19,1,300000),(1087,33,1,400000),(1087,40,1,400000),(2,3,2,100000),(7,3,1,100000)]:
    run(*args)
