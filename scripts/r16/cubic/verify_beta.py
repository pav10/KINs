"""Unconditional part of the certificate: explicit beta >> 0 with beta O_K = (psi - t) O_K; G = beta^{-1}(I+psi X)
integral and totally positive definite.  (No GRH: beta and the unit used are checked directly.)"""
import sys, itertools, cypari2; sys.path.insert(0,'.')
from cub import *
a,t,c1,c0,n=[int(s) for s in sys.argv[1:6]]
g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{c0}')
h0=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
assert pari.poldisc(g)==pari.nfdisc(h0)
rb=pari.polredabs(h0,1); h=rb[0]; psi=rb[1]/n
bnf=None
for prec in (64,128,256,512):
    try: bnf=pari.bnfinit(h,1,precision=prec); break
    except cypari2.PariError: continue
nf=pari.nfinit(h)
Lid=pari.idealhnf(nf,pari.lift(psi-t))
pr=pari.bnfisprincipal(bnf,Lid,1)
gen=pari.Mod(pari.lift(pari.nfbasistoalg(bnf,pr[1])),h)
assert pari.idealhnf(nf,pari.lift(gen))==Lid          # unconditional: gen generates L
us=[pari.Mod(pari.lift(u),h) for u in bnf.bnf_get_fu()]+[pari.Mod(-1,h)]
for u in us: assert abs(pari.norm(u))==1 and pari.denominator(pari.content(pari.nfalgtobasis(nf,pari.lift(u))))==1
beta=None
for es in itertools.product([0,1],repeat=len(us)):
    b=gen
    for e,u in zip(es,us):
        if e: b=b*u
    if tp(b): beta=b; break
assert beta is not None
G=[1/beta, psi/beta, (1+a*psi)/beta]
integral=all(pari.denominator(pari.content(pari.nfalgtobasis(nf,pari.lift(z))))==1 for z in G)
PD=tp(G[0]) and tp(G[0]*G[2]-G[1]**2)
print(n,'beta generates L:',True,'G integral:',integral,'PD:',PD,'log10|coeff beta| ~',len(str(pari.lift(beta))))
