# Per-class ideal count A_C(X) in a quartic CM field vs (2pi)^2 R X/(w sqrt d)  (no 1/h_E factor expected)
import cypari2, math, collections
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
for pol in ['x^4+6*x^2+2','x^4+10*x^2+14','x^4+14*x^2+23']:   # K(sqrt(-delta)) examples
    bnf=pari.bnfinit(pol,1); h=int(bnf.bnf_get_no()); R=float(bnf.bnf_get_reg()); w=int(pari('%s[8][4][1]'%'x' if 0 else 'bnfinit(%s)[8][4][1]'%pol)) if 0 else int(bnf[7][3][0])
    d=abs(int(bnf.nf_get_disc() if hasattr(bnf,'nf_get_disc') else bnf[6][2]))
    X=3000
    L=pari.ideallist(bnf,X)
    cnt=collections.Counter()
    for n in range(X):
        for I in L[n]:
            cnt[str(pari.bnfisprincipal(bnf,I,0))]+=1
    main=(2*math.pi)**2*R*X/(w*math.sqrt(d))
    print(pol,'h',h,'R',round(R,4),'w',w,'d',d,'main/class',round(main,1),'counts',sorted(cnt.values()))
