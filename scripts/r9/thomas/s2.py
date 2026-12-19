import sys, json, time
from th import *
for a in [int(x) for x in sys.argv[1:]]:
    t0=time.time()
    K = Field(a)
    I = tinkova(K)
    assert all(K.tp(x) for x in I)
    bnf = pari.bnfinit(K.pol, 1)
    fu = pari('(b)->b.fu')(bnf); h = int(pari('(b)->b.no')(bnf))
    # check rho, a-rho generate units mod torsion: regulator comparison
    reg = pari('(b)->b.reg')(bnf)
    import mpmath
    lg = lambda x: [mpmath.log(abs(z)) for z in K.emb(x)]
    l1, l2 = lg(K.rho), lg(a-K.rho)
    myreg = abs(l1[0]*l2[1]-l1[1]*l2[0])
    # sails list mod O^{x,+}
    rec = json.load(open(f'sail_{a}.json')) if os.path.exists(f'sail_{a}.json') else None
    ok = None
    if rec:
        zk = [pari(s.replace('a','y')) for s in rec['integral_basis']]
        S = [sum(int(c)*pari.Mod(z,K.pol) for c,z in zip(x,zk)) for N,x in rec['orthants'][0]['indecomposables']]
        # match each sails element to a Tinkova element up to tp unit
        def assoc(x,y):
            q = x/y; cp = pari.charpoly(q)
            return all(pari.denominator(c)==1 for c in pari.Vec(cp)) and abs(int(pari.norm(q)))==1 and K.tp(q)
        m = [sum(assoc(x,y) for y in I) for x in S]
        ok = (len(S)==len(I) and all(c==1 for c in m))
    elts = I + [K.rho*x for x in I]
    cls, reps = square_classes(K, elts)
    kappa = len(reps)
    # do rho-multiples ever share class with list? (rho is not a square?)
    print(dict(a=a, Q=a*a+3*a+3, R=4*a*a+12*a-15, index=K.index, h=h, reg_ratio=float(myreg/reg), n_ind=len(I), sails_match=ok,
               kappa_sq=kappa, rho_square=K.issq(K.rho), sec=round(time.time()-t0,1)), flush=True)
