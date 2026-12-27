import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# independent kappa: (A) sails indecomposables + bnfinit units + all-pairs nfroots; (B) KT list for simplest cubics.
import sys, os, json, itertools
sys.dont_write_bytecode=True
sys.path.insert(0,_os.environ.get('SAILS_PATH', _os.path.join(_R, '..', 'sails')))
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
from sails.compute import compute_field
def tp_gens(bnf):
    nf=bnf.bnf_get_nf() if hasattr(bnf,'bnf_get_nf') else pari('(b)->b.nf')(bnf)
    fu=list(pari('(b)->b.fu')(bnf)); fu=[pari('(b,u)->lift(u)')(bnf,u) for u in fu]
    pol=pari('(b)->b.pol')(bnf)
    # all units mod squares: products of {-1,u1,u2} ; keep tot. positive ones, U+/Gamma reps
    reps=[]
    for e in itertools.product([0,1],repeat=3):
        x=pari(1)
        if e[0]: x=-x
        for i in range(2):
            if e[i+1]: x=x*fu[i]
        sg=pari('(nf,x)->nfeltsign(nf,x)')(nf, pari.Mod(x,pol))
        if all(int(s)==1 for s in sg): reps.append(pari.Mod(x,pol))
    return nf, reps
def kappa_from(nf, elems, reps):
    allel=[e*u for e in elems for u in reps]
    Y=pari.varhigher('Y'); cls=[]
    for x in allel:
        for c in cls:
            if len(pari.nfroots(nf, Y**2 - x*c))>0: break
        else: cls.append(x)
    return len(cls)
mode=sys.argv[1]
if mode=='A':
    rows=[json.loads(l) for l in open((_R + '/data/r7_cubic_fields.jsonl'))]
    for i in map(int,sys.argv[2:]):
        r=rows[i]; res=compute_field(r['coeffs'],tp_only=True); rec=res.record(); nfs=res.K.nf
        bnf=pari.bnfinit(pari('(nf)->nf.pol')(nfs),1); nf,reps=tp_gens(bnf)
        pol=pari('(nf)->nf.pol')(nf)
        ind=[pari.Mod(pari.lift(pari.nfbasistoalg(nfs,pari.Col(list(x)))),pol) for _,x in rec['orthants'][0]['indecomposables']]
        print(json.dumps(dict(disc=rec['disc'],iota=len(ind),Uplus_mod_Gamma=len(reps),kappa=kappa_from(nf,ind,reps))),flush=True)
else:
    for a in map(int,sys.argv[2:]):
        x=pari('x'); pol=x**3-a*x**2-(a+3)*x-1
        bnf=pari.bnfinit(pol,1); nf,reps=tp_gens(bnf)
        assert int(pari('(nf)->nf.disc')(nf))==(a*a+3*a+9)**2
        r=pari.Mod(x,pol); KT=[pari.Mod(1,pol), 1+r+r**2]
        for v in range(a+1):
            for w in range(v*(a+2)+1,(v+1)*(a+1)+1): KT.append(-v-w*r+(v+1)*r**2)
        for e in KT: assert all(int(s)==1 for s in pari.nfeltsign(nf,e))
        res=compute_field([-1,-(a+3),-a,1],tp_only=True).record()
        print(json.dumps(dict(a=a,iota_KT=len(KT),iota_sails=len(res['orthants'][0]['indecomposables']),Uplus_mod_Gamma=len(reps),kappa_KT=kappa_from(nf,KT,reps))),flush=True)
