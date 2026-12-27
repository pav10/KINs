import sys; sys.path.insert(0,'.')
from cub import *
a,t,q=1,1,0
for n in [7,10,13,20,31,50,101,200,333]:
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+x+{q}')
    if not pari.polisirreducible(g): print(n,'red'); continue
    h=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    bnf=pari.bnfinit(h,1)
    nf=bnf[6] if False else pari.bnfinit(h,1)
    y=pari.Mod(pari('x'),h); psi=y/n
    I=pari.idealadd(bnf,1,pari.lift(psi))
    pr=pari.bnfisprincipal(bnf,I)
    # index of Z[...] i.e. is R_F maximal: disc F vs field disc
    dF=pari.poldisc(g)
    print(n,'h',pari.bnfinit(h,1)[7][0][0] if False else pari.member(bnf,'no') if hasattr(pari,'member') else '', 'disc F',dF,'dK',pari.nfdisc(h),'principal?',pr[0], 'gen',pr[1])
