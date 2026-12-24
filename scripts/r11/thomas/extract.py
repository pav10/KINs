import sys, json
import th
from th import pari
from vecs import cone_vectors
a,i,j,t=map(int,sys.argv[1:5])
K=th.Field(a); rho=K.rho; theta=rho*(rho-a)
ei=1+i*theta; ej=1+j*theta; g=t*theta; G=[[ei,g],[g,ej]]
F0=th.free_lattice(K,G); cb=[th.vec_coords(K,v) for v in F0.zb]
nd=int(pari.norm(ei*ej-g*g))
lats=[(cb,F0)]
if not all(e<2 for e in pari.factor(nd)[1]):
    ml,ns=th.maximal_overlattices(K,G,cb,limit=3000); lats=[(cbm,th.lattice_from_cbasis(K,G,cbm)) for cbm,sk in ml]
best=None
for cbm,L in lats:
    o0,g0=cone_vectors(K,L,0); o1,g1=cone_vectors(K,L,1)
    sc=len({(m,n) for m,n,_ in o0})+len({(m,n) for m,n,_ in o1})
    if best is None or sc>best[0]: best=(sc,cbm,L,o0,o1,g0,g1)
sc,cbm,L,o0,o1,g0,g1=best
def vec(v):  # integer coefficient vector on zbasis -> rational coords (len 6) in basis rho^i e_1, rho^i e_2
    return [sum(v[s]*cbm[s][c] for s in range(6)) for c in range(6)]
rec=dict(a=a,i=i,j=j,t=t,detnorm=nd,zbasis=[[str(x) for x in r] for r in cbm],
         cone0=[(m,n,[str(x) for x in vec(v)]) for m,n,v in o0], cone1=[(m,n,[str(x) for x in vec(v)]) for m,n,v in o1])
print(json.dumps(rec))
import numpy as np
print('P1',g1[0].tolist(),'\nMq1',g1[1].tolist(),'\nRr1',g1[2].tolist(),file=sys.stderr)
print('rank1',np.linalg.matrix_rank(np.array([v for _,_,v in o1],dtype=float)),file=sys.stderr)
