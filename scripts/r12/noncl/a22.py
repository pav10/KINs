import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""All O-structures on L = A2+A2 (b_E, Q_E = 3 edge): det class of 2B. Establishes (if always 3*squares) E = K(sqrt -3)."""
import sys
R=(_ROOT + "/")
sys.path[:0]=[R+'scripts/r9/noncl',R+'src']
from xmodel import similarities, build_lattice, certify
from nc_complete import edge_info, classes_of
from lattice import edge_deltas, Bform
from rqf import QF, same_square_class
A=[[2,-1,0,0],[-1,2,0,0],[0,0,2,-1],[0,0,-1,2]]
for D in map(int,sys.argv[1:]):
    dls=edge_deltas(D); Qs=edge_info(D); ks=[k for k in range(len(dls)) if Qs[k]==3]
    sols=similarities(A,D); hist={}
    for X in sols:
        for k in ks:
            try: er,cl,G,basis=certify(D,A,X,dls[k])
            except (AssertionError,StopIteration,UnboundLocalError,ZeroDivisionError): continue
            d=(G[0][0]*G[1][1]-G[0][1]*G[0][1])*4
            is3=same_square_class(d,QF(D,3))
            key=(k,len(er[k][0]),tuple(len(e[0]) for e in er),len(cl),is3)
            hist[key]=hist.get(key,0)+1
    print(D,'Q3 edges',ks,'nX',len(sols))
    for key in sorted(hist,reverse=True): print('   edge,values,per_edge,classes,det~3:',key,hist[key])
