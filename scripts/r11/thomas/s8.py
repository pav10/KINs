"""complete enumeration (as r9 s7.py) + per-cone statistics: for each lattice and k in {0,1}:
(number of cone-target vectors (p=1,T<2a), Z-rank of their span, number of p=0 short vectors, #square classes)"""
import sys, time, pickle
from collections import Counter
from multiprocessing import Pool
import numpy as np
a=int(sys.argv[1]); NW=int(sys.argv[2])
def init():
    global K, tg, T, tab, clsof
    import th as T_; T=T_
    from nf import table
    K=T.Field(a); tg=T.Targets(K); tab=table(K,tg)
    clsof={tab[i]:tg.cls[i] for i in tab}
def stats(L):
    from th import pari
    rho=K.rho; n6=len(L.zb); out=[]
    for k in (0,1):
        sc=rho**(-k)
        def cmn(x):
            c0,c1,c2=[int(t) for t in K.coords(x)]
            return (c0+(c1+a*c2)*a, -(c1+a*c2), c2)
        Bc=[[cmn(L.B[i][j]*sc) for j in range(n6)] for i in range(n6)]
        Tg=[[a*Bc[i][j][0]+Bc[i][j][1] for j in range(n6)] for i in range(n6)]
        V=pari.qfminim(pari.matrix(n6,n6,[x for r in Tg for x in r]), 2*a-1)[2]
        tv=[]; n0=0; tgt=set()
        for t in range(len(V)):
            v=[int(V[i,t]) for i in range(n6)]
            q=[sum(v[i]*v[j]*Bc[i][j][e] for i in range(n6) for j in range(n6)) for e in range(3)]
            if q[0]==1: tv.append(v); tgt.add((k,q[1],q[2]))
            elif q[0]==0: n0+=1
            else: raise Exception(('BADP',q))
        rk=int(np.linalg.matrix_rank(np.array(tv,dtype=float))) if tv else 0
        ncl=len({clsof[t] for t in tgt if t in clsof})
        out.append((len(tv),rk,n0,ncl,tuple(sorted(tgt))))
    return tuple(out)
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
                s,r=F0.sbox(tg); out.append((s,nd,i,j,str(pari.lift(g)),0,stats(F0))); continue
            cb=[vec_coords(K,v) for v in F0.zb]
            ml,ns=maximal_overlattices(K,G,cb,limit=5000)
            if ns>=5000 or any(sk for _,sk in ml): out.append(('WARN',i,j,str(pari.lift(g)),ns,[sk for _,sk in ml if sk]))
            for cbm,sk in ml:
                L=lattice_from_cbasis(K,G,cbm); s,r=L.sbox(tg)
                out.append((s,nd,i,j,str(pari.lift(g)),1,stats(L)))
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
    pickle.dump(res,open(f'stats_{a}.pkl','wb'))
    h=Counter(); hr=Counter(); hc=Counter(); h2=Counter()
    for r in res:
        for st in r[6]:
            h[st[0]]+=1; hr[(st[1],st[0])]+=1; hc[st[3]]+=1
        h2[(r[6][0][3],r[6][1][3])]+=1
    print('a',a,'lattices',len(res),'warns',len(warns),'N2',max(r[0] for r in res))
    print(' vectors per cone',sorted(h.items())); print(' (Zrank,#vec)',sorted(hr.items())); print(' classes per cone',sorted(hc.items())); print(' (cl cone0, cl cone1)',sorted(h2.items()), round(time.time()-t0,1),flush=True)
