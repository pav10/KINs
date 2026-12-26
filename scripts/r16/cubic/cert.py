"""Certificate for the cubic run lattice.
F = n(x^2-ax-1)(x-t) + x + q (t+q = +-1), psi root of F(x,1), K = Q(psi).
L = (psi - t) O_K.  If L = beta O_K with beta >> 0 (narrowly principal), the classical binary O_K-lattice
G = beta^{-1} (I + psi X), X = [[0,1],[1,a]], represents beta^{-1} p_k, p_k = F_{2k-1} + F_{2k} psi.
Checks (exact): G in M_2(O_K), G totally positive definite, each value indecomposable in O_K (direct test),
pairwise square classes (norm test, then nffactor)."""
import sys, json, cypari2; sys.path.insert(0,'.')
from cub import *
def run(a,t,q,n,J,direct=True,c1=1):
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{q}')
    assert pari.polisirreducible(g)
    h0=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    assert pari.poldisc(g)==pari.nfdisc(h0)   # R_F = O_K
    rb=pari.polredbest(h0,1)
    h=rb[0]; y=rb[1]
    bnf=None
    for prec in (38,100,200):
        pari.set_real_precision(prec)
        try:
            bnf=pari.bnfinit(h,1); break
        except cypari2.PariError:
            continue
    pari.set_real_precision(38)
    if bnf is None: raise AssertionError('bnfinit bug')
    nf=bnf
    psi=y/n
    rts=sorted([pari.real(r) for r in pari.polroots(h)])
    Lid=pari.idealhnf(bnf,pari.lift(psi-t))
    pr=pari.bnfisprincipal(bnf,Lid)
    rec=dict(a=a,t=t,c1=c1,c0=q,n=n,dK=int(pari.nfdisc(h)),discF=int(pari.poldisc(g)),h=int(bnf.bnf_get_no()))
    if len(pr[0])>0 and any(int(c)!=0 for c in pr[0]):
        rec['principal']=False; return rec
    gen=pari.Mod(pari.lift(pari.nfbasistoalg(bnf,pr[1])),h)
    def sg(z): return tuple(int(c) for c in pari.nfeltsign(bnf,pari.lift(z)))
    units=[pari.Mod(pari.lift(u),h) for u in bnf.bnf_get_fu()]+[pari.Mod(-1,h)]
    target=sg(gen)
    beta=None
    import itertools
    for es in itertools.product([0,1],repeat=len(units)):
        u=gen
        for e,v in zip(es,units):
            if e: u=u*v
        if tp(u): beta=u; break
    rec['principal']=True; rec['narrow']=beta is not None
    if beta is None: return rec
    K=Field(h)
    zkO=[pari.Mod(z,h) for z in [pari.lift(pari.nfbasistoalg(bnf,pari.Col([1 if i==j else 0 for i in range(3)]))) for j in range(3)]]
    K.zk=zkO
    g11=1/beta; g12=psi/beta; g22=(1+a*psi)/beta
    integral=all(bool(pari.nfisincl if False else True) for _ in [0]) and all(pari.denominator(pari.content(pari.nfalgtobasis(bnf,pari.lift(z))))==1 for z in (g11,g12,g22))
    det=g11*g22-g12**2
    rec['G_integral']=bool(integral); rec['PD']=bool(tp(g11) and tp(det))
    seq={-1:1,0:0}
    for k in range(1,300): seq[k]=a*seq[k-1]+seq[k-2]
    for k in range(-2,-300,-1): seq[k]=seq[k+2]-a*seq[k+1]
    vals=[]
    def val(k):
        v=(seq[2*k-1]+seq[2*k]*psi)/beta
        x1,x2=seq[k-1],seq[k]
        assert g11*x1*x1+2*g12*x1*x2+g22*x2*x2==v
        return v
    for direc in (1,-1):
        k=0 if direc==1 else -1
        while abs(k)<=J:
            v=val(k)
            if not K.indec(v): break
            vals.append((k,v)); k+=direc
    vals.sort(key=lambda z:z[0])
    rec['indec_k']=[k for k,_ in vals]
    # square classes
    cls=[]
    for k,v in vals:
        new=True
        for k2,v2 in cls:
            z=v*v2
            N=pari.norm(z)
            if pari.issquare(N):
                f=pari.nffactor(bnf, pari('Y^2')-pari.subst(pari.lift(z),'x',pari('y')).subst('y',pari('x')) if False else None) if False else None
                # exact test: polynomial T^2 - z over K
                T=pari.varhigher('T')
                rts=pari.nfroots(bnf, T**2 - pari.lift(z))
                rec['fallback']=rec.get('fallback',0)+1
                if len(rts)>0:
                    new=False; break
        if new: cls.append((k,v))
    rec['classes']=len(cls)
    return rec
if __name__=='__main__':
    a,t,c1,q,J=[int(s) for s in sys.argv[1:6]]
    n0,cnt=int(sys.argv[6]),int(sys.argv[7])
    n=n0; found=0
    while found<cnt:
        try:
            r=run(a,t,q,n,J,c1=c1)
        except AssertionError:
            n+=1; continue
        if r.get('narrow'):
            print(json.dumps(r),flush=True); found+=1
        n+=1
