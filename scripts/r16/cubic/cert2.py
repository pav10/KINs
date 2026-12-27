"""Fast certificate for Theorem 6 (no explicit units needed).
For F = n(x^2-ax-1)(x-t) + c1 x + c0:
 (M) disc F == d_K;  (N) L = (psi-t)O_K trivial in the narrow class group (bnrisprincipal, modulus = all real places);
 run: p_k = F_{2k-1}+F_{2k} psi indecomposable in L (exact Fincke-Pohst on Tr(xy/p^2) <= 3), k = 0,1,.. and -1,-2,..;
 classes: p_k p_l not in K^x2 (norm test, then nfroots of T^2 - z).
Under (M),(N): beta^{-1} p_k (beta >> 0 generator of L) are values of the classical PD lattice
G = beta^{-1}(I + psi X) and are indecomposable in O_K (proofs.txt Thm 6), in distinct square classes."""
import sys, json, cypari2; sys.path.insert(0,'.')
from cub import *
def run(a,t,c1,c0,n,need_narrow=True):
    g=pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{c0}')
    if not pari.polisirreducible(g): return None
    h0=pari.Pol(pari.subst(g,'x',pari('x')/n)*n**2)
    if pari.poldisc(g)!=pari.nfdisc(h0): return None          # (M)
    rb=pari.polredabs(h0,1); h=rb[0]; psi=rb[1]/n
    rec=dict(a=a,t=t,c1=c1,c0=c0,n=n,pol=str(h),dK=int(pari.nfdisc(h)))
    bnf=None
    for prec in (64,128,256,512):
        try: bnf=pari.bnfinit(h,0,precision=prec); break
        except cypari2.PariError: continue
    if bnf is None: return None
    import itertools
    S=pari.bnfsignunit(bnf)
    gens=[tuple(int(S[i,j]) for i in range(3)) for j in range(int(pari.matsize(S)[1]))]+[(-1,-1,-1)]
    G=set()
    for es in itertools.product([0,1],repeat=len(gens)):
        sv=(1,1,1)
        for e,gg in zip(es,gens):
            if e: sv=tuple(x*y for x,y in zip(sv,gg))
        G.add(sv)
    Lid=pari.idealhnf(bnf,pari.lift(psi-t))
    pr=pari.bnfisprincipal(bnf,Lid,5)
    assert all(int(c)==0 for c in pr[0])
    fa=pr[1]
    sg=[1,1,1]
    if pari.type(fa)=='t_MAT':
        for i in range(int(pari.matsize(fa)[0])):
            e=int(fa[i,1]); s0=pari.nfeltsign(bnf,fa[i,0])
            for j in range(3):
                if e%2: sg[j]*=int(s0[j])
    else:
        s0=pari.nfeltsign(bnf,fa); sg=[int(c) for c in s0]
    rec['narrow']=tuple(sg) in G
    rec['h']=int(bnf.bnf_get_no())
    if need_narrow and not rec['narrow']: return rec
    Lb=[pari.Mod(pari.lift(pari.nfbasistoalg(bnf,pari.Col([Lid[i,j] for i in range(3)]))),h) for j in range(3)]
    L=Field(h,[pari.lift(b) for b in Lb]); L.zk=Lb
    seq={-1:1,0:0}
    for k in range(1,400): seq[k]=a*seq[k-1]+seq[k-2]
    for k in range(-2,-400,-1): seq[k]=seq[k+2]-a*seq[k+1]
    run=[]
    for d in (1,-1):
        k=0 if d==1 else -1
        while True:
            p=seq[2*k-1]+seq[2*k]*psi
            if not (tp(p) and L.indec(p)): break
            run.append((k,p)); k+=d
    run.sort(key=lambda z:z[0])
    rec['run']=[k for k,_ in run]
    T=pari.varhigher('T')
    reps=[]
    for k,p in run:
        new=True
        for k2,p2 in reps:
            z=p*p2
            if pari.issquare(pari.norm(z)) and len(pari.nfroots(bnf,T**2-pari.lift(z)))>0:
                new=False; break
        if new: reps.append((k,p))
    rec['classes']=len(reps)
    return rec
if __name__=='__main__':
    a,t,c1,c0=[int(s) for s in sys.argv[1:5]]
    n=int(sys.argv[5]); cnt=int(sys.argv[6])
    found=0
    while found<cnt:
        r=run(a,t,c1,c0,n)
        if r is not None and r.get('narrow'):
            print(json.dumps(r),flush=True); found+=1
        n+=1
