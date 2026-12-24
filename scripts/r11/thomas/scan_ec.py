"""Lattices containing two K-independent vectors with values e_i=1+i*theta, e_j (edge chain), B = t*theta (forced shape: B in ker l_1, p=0):
free lattice [[e_i,t theta],[t theta,e_j]] and all its maximal classical overlattices; count cone targets (k=0,1) and square classes."""
import sys, time
import th
from th import pari
from vecs import cone_vectors
def classes(K, tg):
    """tg: list of (k,m,n); number of square classes"""
    a=K.a; rho=K.rho; phi=a-rho; theta=rho*(rho-a)
    el=[rho**k*(1+m*phi+n*theta) for k,m,n in tg]; reps=[]
    for x in el:
        if not any(K.issq(x*y) for y in reps): reps.append(x)
    return len(reps)
def run(a, verbose=3):
    K=th.Field(a); rho=K.rho; theta=rho*(rho-a); best=(0,0); out=[]; nl=0
    for i in range(1,a+4):
        for j in range(i,a+4):
            ei=1+i*theta; ej=1+j*theta
            t=0
            while True:
                g=t*theta; d=ei*ej-g*g
                if not K.tp(d): break
                G=[[ei,g],[g,ej]]; nd=int(pari.norm(d))
                F0=th.free_lattice(K,G); lats=[F0]
                if not all(e<2 for e in pari.factor(nd)[1]):
                    cb=[th.vec_coords(K,v) for v in F0.zb]
                    ml,ns=th.maximal_overlattices(K,G,cb,limit=3000)
                    lats=[th.lattice_from_cbasis(K,G,cbm) for cbm,sk in ml]
                for L in lats:
                    nl+=1
                    o0,_=cone_vectors(K,L,0); o1,_=cone_vectors(K,L,1)
                    t0={(0,m,n) for m,n,_ in o0}; t1={(1,m,n) for m,n,_ in o1}
                    rec=(max(len(t0),len(t1)),len(t0)+len(t1),len(o0),len(o1),i,j,t,nd,sorted(t0),sorted(t1))
                    out.append(rec)
                t+=1
    out.sort(reverse=True)
    print('a',a,'lattices',nl,'max targets per cone',out[0][0],'max total targets',max(r[1] for r in out),flush=True)
    for r in out[:verbose]:
        print('   ',r[:8],r[8],r[9],'classes',classes(K,r[8]+r[9]),flush=True)
    return out
if __name__=='__main__':
    for a in map(int,sys.argv[1:]):
        t0=time.time(); run(a); print('  time',round(time.time()-t0,1),flush=True)
