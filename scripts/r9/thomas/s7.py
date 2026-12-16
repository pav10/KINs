import sys, time, pickle
from collections import Counter
from multiprocessing import Pool
a=int(sys.argv[1]); NW=int(sys.argv[2])
def init():
    global K, tg, th
    import th as T; th=T
    K=T.Field(a); tg=T.Targets(K)
def work(i):
    from th import pari, free_lattice, vec_coords, maximal_overlattices, lattice_from_cbasis, gammas
    out=[]; n=len(tg.elts)
    for j in range(i, n):
        al, be = tg.elts[i], tg.elts[j]
        for g in gammas(K, al, be):
            G=[[al,g],[g,be]]
            nd=int(pari.norm(al*be-g*g))
            F0=free_lattice(K,G)
            if nd==1 or all(e<2 for e in pari.factor(nd)[1]):
                s,r=F0.sbox(tg); out.append((s,nd,i,j,str(pari.lift(g)),0,tuple(sorted(r)))); continue
            cb=[vec_coords(K,v) for v in F0.zb]
            ml,ns=maximal_overlattices(K,G,cb,limit=5000)
            if ns>=5000 or any(sk for _,sk in ml): out.append(('WARN',i,j,str(pari.lift(g)),ns,[sk for _,sk in ml if sk]))
            for cbm,sk in ml:
                L=lattice_from_cbasis(K,G,cbm); s,r=L.sbox(tg)
                out.append((s,nd,i,j,str(pari.lift(g)),1,tuple(sorted(r))))
    return out
if __name__=='__main__':
    t0=time.time()
    import th as T
    K0=T.Field(a); n=2*a*(2*a+3-a)
    T.Targets(K0)
    with Pool(NW, initializer=init, maxtasksperchild=2) as P:
        res=[]
        for o in P.imap_unordered(work, list(range(n))[::-1]): res.extend(o)
    warns=[r for r in res if r[0]=='WARN']
    res=[r for r in res if r[0]!='WARN']
    res.sort(key=lambda r:-r[0])
    print('a',a,'lattices',len(res),'warns',len(warns),warns[:3],'hist',dict(sorted(Counter(r[0] for r in res).items())),'max',res[0][:6],round(time.time()-t0,1),flush=True)
    pickle.dump(res,open(f'full7_{a}.pkl','wb'))
