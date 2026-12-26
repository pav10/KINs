import sys; sys.path.insert(0,'.')
from cub import *
import itertools
def narrow_ok(a,t,c1,c0,n):
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{c0}')
    if not pari.polisirreducible(g): return None
    h=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    bnf=pari.bnfinit(h,1)
    rts=sorted([pari.real(r) for r in pari.polroots(h)])
    def sg(z): return tuple(int(pari.sign(pari.subst(pari.lift(z),"x",r))) for r in rts)
    psi=pari.Mod(pari('x'),h)/n
    gens=[sg(pari.Mod(pari.lift(u),h)) for u in bnf.bnf_get_fu()]+[(-1,-1,-1)]
    G=set()
    for es in itertools.product([0,1],repeat=len(gens)):
        s=(1,1,1)
        for e,gg in zip(es,gens):
            if e: s=tuple(x*y for x,y in zip(s,gg))
        G.add(s)
    pr=pari.bnfisprincipal(bnf,pari.idealhnf(bnf,pari.lift(psi-t)))
    if any(int(c)!=0 for c in pr[0]): return 'np'
    gen=pari.Mod(pari.lift(pari.nfbasistoalg(bnf,pr[1])),h)
    return sg(gen) in G
if __name__=='__main__':
    import math
    for a in [1,2,3]:
        lam=(a+math.sqrt(a*a+4))/2; lp=-1/lam
        for t in range(0,a+1):
            for c1 in [1,2]:
                for e in [1,-1]:
                    c0=e-c1*t
                    if not (c1*lam+c0>0>c1*lp+c0): continue
                    r=[narrow_ok(a,t,c1,c0,n) for n in range(200,240)]
                    r=[x for x in r if x is not None]
                    print(a,t,c1,c0,'narrow',sum(1 for x in r if x is True),'of',len(r),flush=True)
