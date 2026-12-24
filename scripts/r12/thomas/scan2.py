import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Seed scan, type II (and type I): lattices containing a Z-lattice N = <d1,d2> with (cone-0 scaling) Gram
   [[e_i, t*theta],[t*theta, nu + k*theta]],  nu = 2 (type II; N q-isotropic, p|N = diag(1,2)) or nu = 1 (type I).
All maximal classical overlattices of O d1 + O d2; per cone: targets, and CHECK of Theorem R structure:
 P-Gram entries in {0,+-1}; relation P != 0 is an equivalence with <= 4 classes; rank of span <= 4; #vectors <= 8."""
import sys, time
import numpy as np
import th
from th import pari
from vecs import cone_vectors
from scan_ec import classes
def structure(o, P):
    """returns (class sizes sorted) and asserts Theorem R"""
    n=len(o)
    if n==0: return ()
    assert all(P[i,i]==1 for i in range(n)) and np.abs(P).max()<=1, 'P entries'
    lab=[-1]*n; c=0
    for i in range(n):
        if lab[i]<0:
            for j in range(n):
                if P[i,j]!=0: 
                    assert lab[j]<0; lab[j]=c
            c+=1
    for i in range(n):
        for j in range(n): assert (P[i,j]!=0)==(lab[i]==lab[j]), 'not an equivalence'
    rk=np.linalg.matrix_rank(np.array([v for _,_,v in o],dtype=float))
    sizes=tuple(sorted([lab.count(x) for x in range(c)],reverse=True))
    assert c<=4 and rk<=4 and n<=8 and max(sizes)<=4, ('ThmR',sizes,rk)
    return sizes
def run(a, nu, verbose=3):
    K=th.Field(a); rho=K.rho; theta=rho*(rho-a); out=[]; nl=0; b=2*a+3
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
                    s0=structure(o0,g0[0]); s1=structure(o1,g1[0])
                    t0={(0,m,n) for m,n,_ in o0}; t1={(1,m,n) for m,n,_ in o1}
                    out.append((len(t0)+len(t1),max(len(t0),len(t1)),s0,s1,i,k,t,nd,sorted(t0),sorted(t1)))
                t+=1
    out.sort(reverse=True)
    from collections import Counter
    h=Counter((r[2],r[3]) for r in out)
    print('a',a,'nu',nu,'lattices',nl,'max total',out[0][0],'max per cone',max(r[1] for r in out),'ThmR checks OK',flush=True)
    print('   class-size patterns (cone0, cone1) with a cone >= 5 or total >= 8:',sorted([(k_,v) for k_,v in h.items() if max(sum(k_[0]),sum(k_[1]))>=5 or sum(k_[0])+sum(k_[1])>=8]),flush=True)
    for r in out[:verbose]:
        print('   ',r[:8],r[8],r[9],'classes',classes(K,r[8]+r[9]),flush=True)
    return out
def good(a):
    f=pari(f"x^3-{3*a+3}*x^2+{a*(2*a+3)}*x-1"); return pari.poldisc(f)==pari.nfdisc(f)
if __name__=='__main__':
    nu=int(sys.argv[1])
    for a in map(int,sys.argv[2:]):
        if not good(a): print('a',a,'not good'); continue
        t0=time.time(); run(a,nu); print('  time',round(time.time()-t0,1),flush=True)
