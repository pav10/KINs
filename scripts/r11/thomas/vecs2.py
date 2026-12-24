import sys, pickle
import numpy as np
import th
from th import pari
from vecs import cone_vectors
from nf import table
def lattices_for(K, tg, r):
    g=pari.Mod(pari(r[4]),K.pol); G=[[tg.elts[r[2]],g],[g,tg.elts[r[3]]]]
    F0=th.free_lattice(K,G)
    if r[5]==0: return [F0]
    cb=[th.vec_coords(K,v) for v in F0.zb]
    ml,ns=th.maximal_overlattices(K,G,cb,limit=5000)
    return [th.lattice_from_cbasis(K,G,cbm) for cbm,sk in ml]
if __name__=='__main__':
    a=int(sys.argv[1]); thr=int(sys.argv[2]); lim=int(sys.argv[3]); percone=int(sys.argv[4]) if len(sys.argv)>4 else 0
    K=th.Field(a); tg=th.Targets(K); tab=table(K,tg)
    res=pickle.load(open(f'full7_{a}.pkl','rb'))
    cnt=0; seen=set()
    for r in res:
        key=tuple(sorted(tab[i] for i in r[6]))
        pc=max(sum(1 for t in key if t[0]==k) for k in (0,1))
        if r[0]>=thr and pc>=percone:
            if key in seen: continue
            seen.add(key)
            for L in lattices_for(K,tg,r):
                s,rr=L.sbox(tg)
                if tuple(sorted(rr))!=r[6]: continue
                print('=== s',r[0],'detnorm',r[1],'free' if r[5]==0 else 'nonfree')
                for k in (0,1):
                    out,(P,Mq,Rr)=cone_vectors(K,L,k)
                    rk=np.linalg.matrix_rank(np.array([o[2] for o in out],dtype=float)) if out else 0
                    print(' k',k,'targets',[(m,n) for m,n,_ in out],'Zrank',rk)
                    if out: print('P',P.tolist(),'\nMq',Mq.tolist(),'\nRr',Rr.tolist())
                break
            cnt+=1
            if cnt>=lim: break
