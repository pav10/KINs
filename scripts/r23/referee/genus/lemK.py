# Lemma K consistency: max_c N^(c)(y) / (R y/sqrt D + sqrt(R y)) over y grid (PARI classes GRH-conditional)
import cypari2, math, sys, bisect
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def run(D,Ymax):
    bnf=pari.bnfinit(pari('y^2-%d'%D),1); cyc=[int(c) for c in bnf.bnf_get_cyc()]; R=float(bnf.bnf_get_reg()); h=int(bnf.bnf_get_no())
    add=lambda a,b: tuple((x+y)%c for x,y,c in zip(a,b,cyc))
    pr=[]
    for p in pari.primes(pari.primepi(Ymax)):
        p=int(p)
        for P in pari.idealprimedec(bnf,p):
            q=p**int(P[3])
            if q<=Ymax: pr.append((q,tuple(int(a) for a in pari.bnfisprincipal(bnf,P,0))))
    pr.sort(); z0=tuple(0 for _ in cyc); cnt={}; st=[(1,z0,0)]
    while st:
        n,c,i=st.pop(); cnt.setdefault(c,[]).append(n)
        for j in range(i,len(pr)):
            q,pc=pr[j]
            if n*q>Ymax: break
            st.append((n*q,add(c,pc),j))
    for c in cnt: cnt[c].sort()
    rows=[]
    for y in sorted(set([10,100,int(D**0.5),D,10*D,Ymax])):
        if y>Ymax: continue
        a=max(bisect.bisect_left(v,y) for v in cnt.values())
        B=R*y/math.sqrt(D)+math.sqrt(R*y); rows.append((y,a,round(a/B,2)))
    print('D=%d h=%d R=%.2f sqrtD/R=%.2f'%(D,h,R,math.sqrt(D)/R),rows); sys.stdout.flush()
for D in map(int,sys.argv[2:]): run(D,int(sys.argv[1]))
