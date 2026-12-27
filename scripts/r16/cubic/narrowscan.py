import sys; sys.path.insert(0,'.')
from cert import *
a,t,q=[int(s) for s in sys.argv[1:4]]
res=[]
for n in range(int(sys.argv[4]),int(sys.argv[5])):
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+x+{q}')
    if not pari.polisirreducible(g): continue
    h=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    bnf=pari.bnfinit(h,1)
    rts=sorted([pari.real(r) for r in pari.polroots(h)])
    def sg(z): return tuple(int(pari.sign(pari.subst(pari.lift(z),"x",r))) for r in rts)
    psi=pari.Mod(pari('x'),h)/n
    S={sg(pari.Mod(pari.lift(u),h)) for u in bnf.bnf_get_fu()}|{(-1,-1,-1)}
    # group generated
    G={(1,1,1)}
    for s in S:
        G|={tuple(x*y for x,y in zip(s,g0)) for g0 in G}
        G|={tuple(x*y for x,y in zip(s,g0)) for g0 in G}
    pr=pari.bnfisprincipal(bnf,pari.idealhnf(bnf,pari.lift(psi-t)))
    gen=pari.Mod(pari.lift(pari.nfbasistoalg(bnf,pr[1])),h)
    ok=sg(gen) in G
    res.append((n,ok,len(G)))
print(''.join('1' if o else '0' for _,o,_ in res))
print([n for n,o,_ in res if o])
print('sizes',[s for _,_,s in res])
