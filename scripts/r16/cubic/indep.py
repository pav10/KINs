import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Independent check of a certificate with the repo's r7_cubic.box_indecomposable (Tr(beta^2)-ball method)."""
import sys, os, itertools
os.environ.setdefault('SAILS_PATH','/home/user/sails')
sys.path.insert(0,_R+'/scripts')
import r7_cubic as R
pari=R.pari
a,t,c1,c0,n,K=[int(s) for s in sys.argv[1:7]]
g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{c0}')
h0=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
assert pari.poldisc(g)==pari.nfdisc(h0)
rb=pari.polredabs(h0,1); h=rb[0]; y=rb[1]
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
    if R._tp(b): beta=b; break
assert beta is not None
zk=[pari.lift(pari.nfbasistoalg(bnf,pari.Col([1 if i==j else 0 for i in range(3)]))) for j in range(3)]
O=R.Order(h,zk)
seq={-1:1,0:0}
for k in range(1,100): seq[k]=a*seq[k-1]+seq[k-2]
for k in range(-2,-100,-1): seq[k]=seq[k+2]-a*seq[k+1]
for k in range(-K,K+1):
    v=(seq[2*k-1]+seq[2*k]*psi)/beta
    ok,nv=R.box_indecomposable(O,v)
    print(k,ok,nv,int(pari.norm(v)),flush=True)
