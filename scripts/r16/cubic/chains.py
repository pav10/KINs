import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Search chains of indecomposables v_{k+1} = T v_k - v_{k-1} whose bi-infinite extension is totally positive
(=> orbit of a PD X-lattice G = alpha I + mu X, X in Sym2(Z) det 1 tr T).  Prints max chain length per field."""
import sys, os, json, math, itertools
sys.path.insert(0,_os.environ.get('SAILS_PATH','/home/user/sails'))
sys.path.insert(0,'.')
from cub import *
from sails.compute import compute_field
import numpy as np

def field_setup(coeffs):
    res=compute_field(coeffs, tp_only=True)
    rec=res.record()
    pol=pari.Pol(list(reversed([int(c) for c in coeffs])),'x')
    zk=[pari.subst(pari(s),'a',pari('x')) for s in rec['integral_basis']]
    K=Field(pol,zk)
    ind=[K.elt(c) for N,c in rec['orthants'][0]['indecomposables']]
    units=[K.elt(c) for c in rec['tpfu']]
    return K,ind,units,rec
def emb(z,roots):
    l=pari.lift(z)
    return np.array([float(pari.subst(l,'x',r)) for r in roots])
def search(coeffs,Tmax=12,W=6,verbose=False):
    K,ind,units,rec=field_setup(coeffs)
    roots=[pari.real(r) for r in pari.polroots(K.pol)]
    Lu=[np.log(emb(u,roots)) for u in units]
    indset={}
    cache={}
    def isind(z):
        k=str(pari.lift(z))
        if k not in cache: cache[k]=K.indec(z)
        return cache[k]
    best=(0,None)
    reps=[(z,np.log(emb(z,roots))) for z in ind]
    for T in range(3,Tmax+1):
        lk=math.log((T+math.sqrt(T*T-4))/2)
        for i,(z0,l0) in enumerate(reps):
            for j,(z1,l1) in enumerate(reps):
                for m,n in itertools.product(range(-W,W+1),repeat=2):
                    l=l1+m*Lu[0]+n*Lu[1]-l0
                    if np.all(np.abs(l)<lk-1e-12):
                        v1=z1*units[0]**m*units[1]**n
                        v0=z0
                        # exact ratio check: T v0 - v1 >>0 handled by A,B>0: kappa v0 - v1 >0 and v1 - v0/kappa>0 -> check by chain positivity both ways numerically ok
                        chain=[v0,v1]
                        # forward
                        L=2
                        a_,b_=v0,v1
                        while True:
                            c=T*b_-a_
                            if isind(c): L+=1; a_,b_=b_,c
                            else: break
                            if L>60: break
                        a_,b_=v1,v0
                        while True:
                            c=T*b_-a_
                            if isind(c): L+=1; a_,b_=b_,c
                            else: break
                            if L>60: break
                        if L>best[0]: best=(L,(T,i,j,m,n))
    return best, rec
if __name__=='__main__':
    coeffs=[int(c) for c in sys.argv[1].split(',')]
    print(search(coeffs)[0])
