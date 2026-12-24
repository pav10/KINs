import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Seed scan for isotropic lattices of type hex / F5: N = <n1,n2>, cone-0 Gram [[2+k1 th, 1+t th],[1+t th, nu2+k2 th]],
nu2 = 2 (hex) or 3 (F5); (cone-1 side: Q'(n) = (0, b nu - k, nu), need a nu <= b nu - k <= 4a-1).
All maximal classical overlattices; class-size patterns of both cones (Theorem R asserted); max totals."""
import sys, time
from collections import Counter
from math import isqrt
import th
from th import pari
from vecs import cone_vectors
from scan2 import structure, good
from scan_ec import classes
def run(a,nu2):
    K=th.Field(a); rho=K.rho; theta=rho*(rho-a); b=2*a+3; out=[]; nl=0
    rng=lambda nu: range(max(0,b*nu-4*a+1),(a+3)*nu+1)
    for k1 in rng(2):
        for k2 in rng(nu2):
            if nu2==2 and k2<k1: continue
            e1=2+k1*theta; e2=nu2+k2*theta; tm=isqrt(k1*k2)+2
            for t in range(-tm,tm+1):
                k3=k1+k2-2*t   # Q(n1-n2) = (2+nu2-2) + k3 theta
                g=1+t*theta; d=e1*e2-g*g
                if not K.tp(d): continue
                G=[[e1,g],[g,e2]]; nd=int(pari.norm(d))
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
                    out.append((len(t0)+len(t1),max(len(t0),len(t1)),s0,s1,k1,k2,t,nd,sorted(t0),sorted(t1)))
    out.sort(reverse=True); h=Counter((r[2],r[3]) for r in out)
    print('a',a,'nu2',nu2,'lattices',nl,'max total',out[0][0],'max per cone',max(r[1] for r in out),'ThmR OK',flush=True)
    print('   patterns:',sorted(h.items(),key=lambda kv:-sum(kv[0][0])-sum(kv[0][1]))[:8],flush=True)
    for r in out[:2]: print('   ',r[:8],r[8],r[9],'classes',classes(K,r[8]+r[9]),flush=True)
if __name__=='__main__':
    nu2=int(sys.argv[1])
    for a in map(int,sys.argv[2:]):
        if good(a):
            t0=time.time(); run(a,nu2); print('  time',round(time.time()-t0,1),flush=True)
