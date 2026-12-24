import sys
import numpy as np
import th
from th import pari
from vecs import cone_vectors
def X(K,m,n):
    a=K.a; rho=K.rho; return 1+m*(a-rho)+n*rho*(rho-a)
def cmn(K,x):
    a=K.a; c0,c1,c2=[int(t) for t in K.coords(x)]
    return (c0+(c1+a*c2)*a, -(c1+a*c2), c2)
def explore(a,t1,t2,thr=3,verbose=True):
    K=th.Field(a); x1=X(K,*t1); x2=X(K,*t2); res=[]
    for g in th.gammas(K,x1,x2):
        for sg in (1,-1):
            gg=sg*g; G=[[x1,gg],[gg,x2]]; d=x1*x2-gg*gg; nd=int(pari.norm(d))
            F0=th.free_lattice(K,G); lats=[('free',F0)]
            if not all(e<2 for e in pari.factor(nd)[1]):
                cb=[th.vec_coords(K,v) for v in F0.zb]
                ml,ns=th.maximal_overlattices(K,G,cb,limit=2000)
                lats=[('max',th.lattice_from_cbasis(K,G,cbm)) for cbm,sk in ml]
            for nm,L in lats:
                o0,g0=cone_vectors(K,L,0); o1,g1=cone_vectors(K,L,1)
                if max(len(o0),len(o1))>=thr:
                    res.append((cmn(K,gg),nd,nm,[(m,n) for m,n,_ in o0],[(m,n) for m,n,_ in o1]))
                    if verbose:
                        print('gamma',cmn(K,gg),'detnorm',nd,pari.factor(nd),nm,'issq(d/rho)',K.issq(d/K.rho),'issq(d)',K.issq(d))
                        for o,(P,Mq,Rr) in ((o0,g0),(o1,g1)):
                            print('  targets',[(m,n) for m,n,_ in o]); print('  P',P.tolist(),'Mq',Mq.tolist(),'Rr',Rr.tolist())
            if sg==1 and g==0: break
    return res
if __name__=='__main__':
    a=int(sys.argv[1]); t1=tuple(map(int,sys.argv[2].split(','))); t2=tuple(map(int,sys.argv[3].split(',')))
    explore(a,t1,t2,int(sys.argv[4]) if len(sys.argv)>4 else 3)
