import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Exact S_nc(K,2) for s = 2 (complete, see Lemma F in report):
if s_sq(M) >= 3 then M or sigma(M) has two b_{E1}-roots v1, v2 with distinct values 1+x1 mu, 1+x2 mu
(pigeonhole on 2 edges; E2 = sigma E1 mod squares), 2B(v1,v2) = c + y mu, c in {0,1} (sign of v2);
M is a Q-integral overlattice of O v1 + O v2; s_sq is monotone under overlattices -> maximal isotropic submodules."""
import sys, time, json
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r9/noncl',R+'src']
from fractions import Fraction as F
from rqf import QF
from complete import FieldData, overlattice_basis
from nc_complete import NCDisc, edge_roots, classes_of
from edge_nc import edges, adm_beta
from lattice import Bform, edge_deltas

def frames(D, edge=0):
    ed,s=edges(D)
    nu,mu,u=ed[edge]
    pts=[nu+mu*t for t in range(u+1)]
    for a in range(u+1):
        for b in range(a+1,u+1):
            for be in adm_beta(pts[a],pts[b],nu,mu):
                det=pts[a]*pts[b]-be*be
                if not det.is_tot_pos(): continue
                # c = Tr(delta 2be) in {-1,0,1}; keep c in {0,1} by sign
                b2=be*2
                # c coefficient: b2 = c nu + n mu
                yield a,b,pts[a],pts[b],b2

def cval(D,b2,nu,mu):
    from edge_nc import delta_of
    return (delta_of(nu,mu)*b2).trace()

def S2(D, verbose=False, allrec=False):
    t0=time.time()
    fd=FieldData(D); ar=fd.ar; two=QF(D,2); half=F(1,2)
    ed,s=edges(D); assert s==2
    nu,mu,u=ed[0]; k=int(-mu.norm())
    best=2; rec=None; nfr=nlat=0; hist={}
    recs=[]
    for a,b,al,be,b2 in frames(D):
        if cval(D,b2,nu,mu)<0: continue
        nfr+=1
        A=NCDisc(ar, ar.from_qf(al*two), ar.from_qf(b2), ar.from_qf(be*two))
        G2=[[al*two,b2],[b2,be*two]]; G=[[al,b2*half],[b2*half,be]]
        for P,gens,m in A.isotropic_submodules():
            if not m: continue
            nlat+=1
            basis=overlattice_basis(fd,G2,gens)
            er=edge_roots(D,G,G2,basis)
            allv=[v for vals,_ in er for v in vals]
            n=len(classes_of(allv))
            pe=tuple(len(v) for v,_ in er); rt=tuple(r for _,r in er)
            # n = norm of det ideal of 2B on M: det(G2)*N... compute via index
            key=(n,pe,rt); hist[key]=hist.get(key,0)+1
            if n>best:
                best=n; rec=dict(frame=[a,b,str(b2)],gens=[list(g) for g in gens],per_edge=pe,roots=rt)
    return dict(D=D,u=u,k=k,S_nc=best,frames=nfr,lattices=nlat,best=rec,
                hist={str(k_):v for k_,v in sorted(hist.items(),reverse=True)[:8]},sec=round(time.time()-t0,1))

if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        print(json.dumps(S2(D)),flush=True)
