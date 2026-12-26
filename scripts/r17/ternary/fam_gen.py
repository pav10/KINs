"""R17/T3 Theorems 3/4 certificate (c = 1: s = 1, unit edge): K = Q(sqrt D), D = a^2 + c, c | 2a, c >= 2, u = 2a/c, D squarefree, D = 2,3 mod 4.
N_v = (O^3, I + mu v v^T), mu = a + sqrt D, |v|^2 = u, v_i^2 distinct nonzero.  Claims: unimodular, values
1 + v_i^2 mu (edge [1, eps]) and 1 + v_i^2 mu' (conjugate edge), s_sq = 6 = 3s.
Usage: fam_s2.py a c v1 v2 v3"""
import sys, json
from ovl import *
from flist import cf_period
from sympy import factorint
a,c,v1,v2,v3=map(int,sys.argv[1:6]); v=[v1,v2,v3]
assert (2*a)%c==0; u=2*a//c; assert sum(x*x for x in v)==u
D=a*a+c; fac=factorint(D)
assert all(e==1 for e in fac.values()) and D%4 in (2,3)
cf=cf_period(D); assert cf==([u,2*a] if c>1 else [2*a]), cf
Z=QF(D,0,0); one=QF(D,1,0); mu=QF(D,a,1); mub=mu.conj(); eps=one+mu*u
assert eps.norm()==1
G=[[(one if i==j else Z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
dt=check_classical_tp(G); assert dt==eps          # unimodular (det = eps)
# explicit vectors: e_i (value 1 + v_i^2 mu) and e_i + v_i mu' v (value 1 + v_i^2 mu')
for i in range(3):
    ei=[one if k==i else Z for k in range(3)]
    xi=[ei[k]+mub*(v[i]*v[k]) for k in range(3)]
    assert bform(G,ei,ei)==one+mu*(v[i]**2) and bform(G,xi,xi)==one+mub*(v[i]**2)
from edgemodel import field
fd=field(D); E=fd['edges'][0]
assert len(fd['edges'])==len(cf)
assert E['u']==u and E['Q']==c and (E['al']==one and E['mu']==mu or E['al']*E['mu'].inv()==one*mu.inv()), (E['al'],E['mu'])
cl,per=classes(D,G)
norms={t:1+c*t*(u-t) for t in sorted(x*x for x in v)}
print(json.dumps(dict(D=D,factor=str(fac),cf=cf,a=a,c=c,u=u,v=v,classes=len(cl),per_edge=[sorted(str(x) for x in p) for p in per],
                      norms=norms, norm_factors={t:str(factorint(N)) for t,N in norms.items()})))
