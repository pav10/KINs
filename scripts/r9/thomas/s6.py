import sys, time, pickle
from collections import Counter
from th import *
a=int(sys.argv[1]); K=Field(a); tg=Targets(K); t0=time.time()
n=len(tg.elts); res=[]; nfr=0; skips=0; ovl=0
for i in range(n):
    for j in range(i, n):
        al, be = tg.elts[i], tg.elts[j]
        for g in gammas(K, al, be):
            nfr+=1
            G=[[al,g],[g,be]]
            det=al*be-g*g; nd=int(pari.norm(det))
            F0=free_lattice(K,G)
            if int(pari.core(nd))==nd or True and all(e<2 for e in pari.factor(nd)[1]):
                s,_=F0.sbox(tg); res.append((s,nd,i,j,str(pari.lift(g)),0)); continue
            cb=[vec_coords(K,v) for v in F0.zb]
            ml,ns=maximal_overlattices(K,G,cb,limit=2000)
            if ns>=2000 or any(len(sk) for _,sk in ml): print('LIMIT/SKIP',i,j,g,[sk for _,sk in ml if sk])
            ovl+=1
            for cbm,sk in ml:
                skips+=len(sk)
                L=lattice_from_cbasis(K,G,cbm); s,_=L.sbox(tg)
                res.append((s,nd,i,j,str(pari.lift(g)),1))
res.sort(reverse=True)
print('a',a,'frames',nfr,'with overlattices',ovl,'skips',skips,'hist',dict(sorted(Counter(r[0] for r in res).items())),'top',res[:6],round(time.time()-t0,1),flush=True)
pickle.dump(res,open(f'full_{a}.pkl','wb'))
