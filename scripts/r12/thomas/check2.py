import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Checks of the cross-cone lemmas on seed lattices (N = <d1,d2>, cone-0 Gram [[e_i,t th],[t th, nu+k th]]):
for every cone-0 target vector v != +-d1,+-d2 with (c,s) = (p,q)(B(v,d_k)), k=1,2:
 nu=1 (Lemma X): (c,s) = (0,0) ['orth'], or exceptional: s = -c = +-e_k, m in {a-2,a-1} ['exc'];
 nu=2 (Lemma Y): 'orth', or exceptional w.r.t. d1, or s = (0,+-1), c in {0,(0,+-1)}, 2m >= a-3 ['Y'];
 (P*): if cone 1 has two classes (two p1-orthogonal targets) then no 'orth' vector with m >= 1; and none at all outside N.
 Also: all cone-1 targets are q-orthogonal to N; cone-1 class sizes."""
import sys
from collections import Counter
import numpy as np
import th
from th import pari
from vecs import cone_vectors
from scan2 import structure, good
def run(a,nu):
    K=th.Field(a); rho=K.rho; theta=rho*(rho-a); b=2*a+3; cnt=Counter(); nl=0
    def cmn(x):
        c0,c1,c2=[int(t) for t in K.coords(x)]; return (c0+(c1+a*c2)*a, -(c1+a*c2), c2)
    for i in range(0,a+4):
        for k in (range(i,a+4) if nu==1 else range(0,2*b+1)):
            ei=1+i*theta; ej=nu+k*theta
            if not K.tp(ej): continue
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
                    o0,g0=cone_vectors(K,L,0); o1,g1=cone_vectors(K,L,1)
                    s1=structure(o1,g1[0]); k1=len(s1)
                    def Bd(cv):
                        v=[sum(cv[s]*L.zb[s][e] for s in range(6)) for e in range(2)]
                        return [cmn(v[0]*G[0][e]+v[1]*G[1][e]) for e in range(2)], v
                    for m,n,cv in o1:
                        (B1,B2),v=Bd(cv); assert B1[1]==0 and B2[1]==0, 'cone-1 target not q-orth to N'
                    for m,n,cv in o0:
                        (B1,B2),v=Bd(cv)
                        if (v[0]==0 and (v[1]==1 or v[1]==-1)) or (v[1]==0 and (v[0]==1 or v[0]==-1)): cnt['in N']+=1; continue
                        c=(B1[0],B2[0]); s=(B1[1],B2[1])
                        if s==(0,0):
                            assert c==(0,0) or (m==0), ('orth',c,m); cnt['orth']+=1
                            assert k1<2 , ('P* violated',a,i,k,t,m,n)
                        elif s[1]==0 and abs(s[0])==1 and c==(-s[0],0):
                            assert m in (a-2,a-1); cnt['exc1 m=%s'%('a-1' if m==a-1 else 'a-2')]+=1
                        elif nu==1 and s[0]==0 and abs(s[1])==1 and c==(0,-s[1]):
                            assert m in (a-2,a-1); cnt['exc2 m=%s'%('a-1' if m==a-1 else 'a-2')]+=1
                        elif nu==2 and s[0]==0 and abs(s[1])==1 and c[0]==0 and abs(c[1])<=1:
                            assert 2*m>=a-3; cnt['Y c2s2=%d'%(c[1]*s[1])]+=1
                        else: raise Exception(('UNEXPECTED',a,nu,i,k,t,m,n,c,s))
                    cnt[('sizes1',s1)]+=1
                t+=1
    print('a',a,'nu',nu,'lattices',nl,'all lemma checks OK;',sorted((str(k_),v) for k_,v in cnt.items() if not isinstance(k_,tuple)),flush=True)
if __name__=='__main__':
    nu=int(sys.argv[1])
    for a in map(int,sys.argv[2:]):
        if good(a): run(a,nu)
