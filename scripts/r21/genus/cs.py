# R21/UB check of Lemma CS: for every class C of a quartic CM field E = K(sqrt(-delta)):
#  (1) C * conj(C) lies in iota(Cl(K))   (extended classes)
#  (2) A_C(X)^2 <= sum_{D in C conj(C), N D < X^2} tau_E(D)    (fibre count of (B1,B2) -> B1*conj(B2))
#  (3) A_ext(Y) := max over extended classes c of #{D in iota(c), N D < Y}  vs  Y/sqrt(D) + sqrt(Y)
# Outcomes: a failure of (1) or (2) refutes the Cauchy-Schwarz step of Thm U (proofs.txt); success is a vacuous check.
import cypari2, sys, math, collections
pari=cypari2.Pari(); pari.allocatemem(4*10**9)
def run(D,x0,y0,X):
    nd=x0*x0-D*y0*y0
    pol='t^4+%d*t^2+%d'%(2*x0,nd)
    bnf=pari.bnfinit(pari(pol),1)
    cyc=[int(c) for c in bnf.bnf_get_cyc()]; h=int(bnf.bnf_get_no())
    # conjugation t -> -t
    sig=pari('-t')
    # K = Q(sqrt D) inside E: sqrt D = (t^2 + x0)/y0 * ... : t^2 = -delta = -(x0+y0 s) => s = -(t^2+x0)/y0
    bnfK=pari.bnfinit(pari('y^2-%d'%D),1)
    gensK=bnfK.bnf_get_gen()
    def cls(I): return tuple(int(a) for a in pari.bnfisprincipal(bnf,I,0))
    def add(a,b): return tuple((x+y)%c for x,y,c in zip(a,b,cyc))
    ext=set([tuple(0 for _ in cyc)])
    for g in gensK:
        # extend ideal g (2-elt HNF over K) to E
        a,b=pari.idealtwoelt(bnfK,g)
        bb=pari.subst(pari.lift(pari.nfbasistoalg(bnfK,b)),'y',pari('-(t^2+%d)/%d'%(x0,y0)))
        I=pari.idealhnf(bnf,a,bb); c=cls(I)
        new=set(ext)
        for e in ext:
            z=e
            for _ in range(h): z=add(z,c); new.add(z)
        ext=new
    L=pari.ideallist(bnf,X*X)
    cnt=collections.Counter(); tauD=collections.Counter(); conj={}
    for n in range(1,X*X+1):
        for I in L[n-1]:
            c=cls(I)
            if n<X:
                cnt[c]+=1
                if c not in conj:
                    Ib=pari.nfgaloisapply(bnf,sig,I); conj[c]=cls(Ib)
            tauD[c]+=int(pari.matsize(pari.idealfactor(bnf,I))[0]) and int(pari.vecprod([e+1 for e in pari.idealfactor(bnf,I)[1]]))
    # A_ext
    Lc=collections.Counter()
    for n in range(1,X*X+1):
        for I in L[n-1]:
            c=cls(I)
            if c in ext: Lc[c]+=1
    ok1=all(add(c,conj[c]) in ext for c in conj)
    worst=max(cnt[c]**2/tauD[add(c,conj[c])] for c in cnt)
    Y=X*X; aext=max(Lc.values())
    print('D',D,'delta',(x0,y0),'N',nd,'h_E',h,'cyc',cyc,'|ext|',len(ext),'X',X,
          'maxA_C',max(cnt.values()),'ok(1)',ok1,'max A_C^2/sum tau',round(worst,3),
          'A_ext(X^2)',aext,'Y/sqrtD+sqrtY',round(Y/math.sqrt(D)+math.sqrt(Y),1)); sys.stdout.flush()
for D,x0,y0,X in [(23,5,1,40),(47,7,1,40),(79,9,1,40),(167,13,1,35),(223,15,1,35),(359,19,1,35),(14,4,1,40),(1087,33,1,30)]:
    run(D,x0,y0,X)
