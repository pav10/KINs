import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Cross-check with the sails package (read-only): the values beta^{-1} p_k are indecomposables of O_K."""
import sys, itertools
sys.path.insert(0,_os.environ.get('SAILS_PATH','/home/user/sails')); sys.path.insert(0,'.')
from cub import *
from sails.compute import compute_field
a,t,c1,c0,n,K=[int(s) for s in sys.argv[1:7]]
g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{c0}')
h0=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
rb=pari.polredabs(h0,1); h=rb[0]; y=rb[1]
coeffs=[int(c) for c in pari.Vecrev(h)]
res=compute_field(coeffs,tp_only=True); rec=res.record()
zk=[pari.Mod(pari.subst(pari(s),'a',pari('x')),h) for s in rec['integral_basis']]
inds=[sum(int(c)*b for c,b in zip(co,zk)) for N,co in rec['orthants'][0]['indecomposables']]
print('field',coeffs,'#indec mod U+',len(inds))
bnf=pari.bnfinit(h,1)
psi=y/n
pr=pari.bnfisprincipal(bnf,pari.idealhnf(bnf,pari.lift(psi-t)))
gen=pari.Mod(pari.lift(pari.nfbasistoalg(bnf,pr[1])),h)
us=[pari.Mod(pari.lift(u),h) for u in bnf.bnf_get_fu()]+[pari.Mod(-1,h)]
beta=None
for es in itertools.product([0,1],repeat=len(us)):
    b=gen
    for e,u in zip(es,us):
        if e: b=b*u
    if tp(b): beta=b; break
seq={-1:1,0:0}
for k in range(1,100): seq[k]=a*seq[k-1]+seq[k-2]
for k in range(-2,-100,-1): seq[k]=seq[k+2]-a*seq[k+1]
def isunit_tp(z):
    return tp(z) and abs(int(pari.norm(z)))==1 and all(pari.denominator(c)==1 for c in pari.nfalgtobasis(bnf,pari.lift(z)))
for k in range(-K,K+1):
    v=(seq[2*k-1]+seq[2*k]*psi)/beta
    hit=[i for i,x in enumerate(inds) if pari.norm(x)==pari.norm(v) and isunit_tp(v/x)]
    print(k, 'in sails list' if hit else 'NOT in list', int(pari.norm(v)))
