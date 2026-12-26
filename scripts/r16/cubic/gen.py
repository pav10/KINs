import sys; sys.path.insert(0,'.')
from cub import *
for n in [7,10,13,31]:
    g=pari(f'{n}*(x^2-x-1)*(x-1)+x')
    h=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    bnf=pari.bnfinit(h,1)
    y=pari.Mod(pari('x'),h); psi=y/n
    I=pari.idealadd(bnf,1,pari.lift(psi))
    pr=pari.bnfisprincipal(bnf,I)
    gen=pari.nfbasistoalg(bnf,pr[1])
    gen=pari.Mod(pari.lift(gen),h)
    print(n, 'gen in psi:', pari.subst(pari.lift(gen),'x',pari('x')*n), 'N',pari.norm(gen), 'inv', pari.subst(pari.lift(1/gen),'x',pari('x')*n))
