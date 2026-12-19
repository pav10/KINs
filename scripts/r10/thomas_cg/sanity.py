import cypari2, sys, math; pari=cypari2.Pari(); pari.allocatemem(2*10**9, silent=True)
for a in map(int, sys.argv[1:]):
    b=2*a+3
    P=pari(f"x^2*(x^2+{a})*(x^2+{b})+1"); f=pari(f"x^3-{a+b}*x^2+{a*b}*x-1")
    bE=pari.bnfinit(P); bK=pari.bnfinit(f)
    hm=int(bE.bnf_get_no())//int(bK.bnf_get_no())
    L=pari.lfundiv(pari.lfuncreate(P), pari.lfuncreate(f))
    v=pari.lfun(L,1)
    dE=abs(int(pari.nfdisc(P))); dK=int(pari.nfdisc(f))
    pred=2*2/(2*math.pi)**3*math.sqrt(dE/dK)*float(pari.real(v))
    print(a,'h-',hm,'analytic',round(pred,4), flush=True)
