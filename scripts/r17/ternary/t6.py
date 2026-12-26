from glue2 import *
from math import isqrt
import sys
D,d,G=setup(30,29,0,707221,28); eps=d['eps']; m=28
i2=int(sys.argv[1]); fac=float(sys.argv[2])
g1=G(5); g2=[[eps*x for x in row] for row in G(i2)]
# sail points: values of L1, L2 on all edges (window 1 and 2) via classes(...,) per-edge lists
cl1,per1=classes(D,g1); cl2,per2=classes(D,g2)
pts=[v for p in per1+per2 for v in p]
# add intermediate points along edges: alpha + t mu  -- use edge data
from lattice import edge_deltas
print("n pts",len(pts))
V1={};V2={}
for x in pts:
    kap=x.conj(); cap=int(fac*(x.norm()*m**8)**0.5)+1
    for V,g in ((V1,g1),(V2,g2)):
        for val,vs in tvecs(D,g,kap,cap).items():
            if val.norm()<=m**8: V.setdefault(val,set()).update(vs)
print(len(V1),len(V2))
com=set(V1)&set(V2); print("common",len(com))
for A in com: print(A,A.norm())
import pickle; pickle.dump((V1,V2),open('v_%d.pkl'%i2,'wb'))
