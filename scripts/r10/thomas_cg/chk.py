import cypari2; pari=cypari2.Pari(); pari.allocatemem(10**9,silent=True)
for a in range(1,61):
    b=2*a+3
    f=pari(f"x^3-{a+b}*x^2+{a*b}*x-1")
    iK=pari.poldisc(f)//pari.nfdisc(f)
    P=pari(f"x^2*(x^2+{a})*(x^2+{b})+1")
    iE=pari.poldisc(P)//pari.nfdisc(P)
    print(a, 'indexK^2',iK,'indexE^2',iE, 'discK',pari.nfdisc(f), pari.factor(pari.nfdisc(f)))
