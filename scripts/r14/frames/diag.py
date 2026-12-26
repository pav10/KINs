"""List the represented indecomposables of M~ (or run lattice) per edge with class labels."""
from lib import *
from lattice import edge_deltas, enum_short_reduced, vec_value, Bform
from rqf import same_square_class
def values(D,G):
    basis=basisK(D); res=[]
    for dlt in edge_deltas(D):
        Td=[[int((dlt*Bform(G,basis[a],basis[b])).trace()) for b in range(4)] for a in range(4)]
        vals=[]
        for nv,vv in enum_short_reduced(Td,1):
            v=vec_value(D,G,basis,vv)
            if v not in vals: vals.append(v)
        res.append(vals)
    return res
def label(res):
    reps=[]; lab=[]
    for vals in res:
        L=[]
        for v in vals:
            for k,c in enumerate(reps):
                if same_square_class(v,c): L.append(k); break
            else: reps.append(v); L.append(len(reps)-1)
        lab.append(L)
    return lab,reps
