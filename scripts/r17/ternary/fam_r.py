"""Rank-r version: D = a^2 + c, c | 2a, u = 2a/c, v in Z^r, |v|^2 = u, v_i^2 distinct nonzero.
N_v = (O^r, I + mu v v^T).  Usage: fam_r.py a c v1 ... vr"""
import sys, json
from ovl import *
from flist import cf_period
from sympy import factorint
a,c=map(int,sys.argv[1:3]); v=list(map(int,sys.argv[3:])); r=len(v)
assert (2*a)%c==0; u=2*a//c; assert sum(x*x for x in v)==u
D=a*a+c; fac=factorint(D); assert all(e==1 for e in fac.values()) and D%4 in (2,3)
cf=cf_period(D); assert cf==([u,2*a] if c>1 else [2*a]), cf
Z=QF(D,0,0); one=QF(D,1,0); mu=QF(D,a,1); mub=mu.conj()
G=[[(one if i==j else Z)+mu*(v[i]*v[j]) for j in range(r)] for i in range(r)]
dt=check_classical_tp(G); assert dt==one+mu*u and dt.norm()==1
for i in range(r):
    ei=[one if k==i else Z for k in range(r)]; xi=[ei[k]+mub*(v[i]*v[k]) for k in range(r)]
    assert bform(G,ei,ei)==one+mu*(v[i]**2) and bform(G,xi,xi)==one+mub*(v[i]**2)
from edgemodel import field
fd=field(D); E=fd['edges'][0]
assert len(fd['edges'])==len(cf)
assert E['u']==u and E['Q']==c and (E['al']==one and E['mu']==mu or E['al']*E['mu'].inv()==one*mu.inv()), (E['al'],E['mu'])
cl,per=classes(D,G)
print(json.dumps(dict(D=D,factor=str(fac),cf=cf,r=r,s=len(cf),v=v,classes=len(cl),per_edge=[len(p) for p in per])))
