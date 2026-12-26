import cypari2, math
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
def fib(k):
    a,b=0,1
    for _ in range(k): a,b=b,a+b
    return a
for m in [11,13,17,21,29]:
    n = fib(m)*fib(m-2)
    f = pari(f"{n}*x^3-2*{n}*x^2+x+{n}")
    g = pari.polredbest(f)
    nf = pari.nfinit(g); d = int(pari.nfdisc(g))
    bnf = pari.bnfinit(g, 1)
    R = float(bnf.bnf_get_reg()); h = int(bnf.bnf_get_no())
    print(m, "n=",n, "d_K=%.3e"%d, "log d=%.1f"%math.log(d), "h=",h, "R=%.2f"%R, "classes(m-2)=",m-2, "ratio N2/R>=%.3f"%((m-2)/R), flush=True)
