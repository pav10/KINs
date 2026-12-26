import sys; sys.path.insert(0,'.')
from cub import *
a,t,q=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
for n in range(int(sys.argv[4]),int(sys.argv[5])):
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+x+{q}')
    if not pari.polisirreducible(g): continue
    h=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    bnf=pari.bnfinit(h,1)
    y=pari.Mod(pari('x'),h); psi=y/n
    rts=sorted([pari.real(r) for r in pari.polroots(h)])
    def sg(z): return tuple(1 if float(pari.subst(pari.lift(z),'x',r))>0 else -1 for r in rts)
    fu=[pari.Mod(pari.nfbasistoalg(bnf,u) if False else pari.lift(u),h) for u in pari.member(bnf,'fu')] if hasattr(pari,'member') else None
    fu=pari.bnf_get_fu(bnf) if hasattr(pari,'bnf_get_fu') else bnf.bnf_get_fu()
    us=[pari.Mod(pari.lift(u),h) for u in fu]
    print(n, 'sign(psi-t)',sg(psi-t), 'unit signs',[sg(u) for u in us], [pari.subst(pari.lift(u),'x',pari('x')*n) for u in us][:2])
