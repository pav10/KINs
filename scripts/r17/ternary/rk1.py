from ovl import *
from edgemodel import field
from flist import cf_period
from sympy import factorint
import sys
n=int(sys.argv[1]); v=list(map(int,sys.argv[2:5])); D=n*n+2
print(D, factorint(D), cf_period(D))
fd=field(D); e=fd['edges'][0]; al,mu=e['al'],e['mu']; print(al,mu)
Z=QF(D,0,0)
G=[[(al if i==j else Z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
print('det',check_classical_tp(G))
cl,per=classes(D,G); print(len(cl),[ [str(x) for x in p] for p in per])
