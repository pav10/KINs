import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# CERTIFIED check of Cor CM(b): for a unimodular lattice of type (A,B) with two values on a non-unit edge E,
# every odd prime p | Q_E, p ∤ D, has (|A|^2 / p) = 1.
import sys, json
sys.path.insert(0,_R+'/scripts/r12/s34'); sys.path.insert(0,_R+'/src')
from unimod import *
from sympy import factorint, legendre_symbol
cases=[(24701,(0,1,4),(-6,-29,24)),(35113,(0,1,6),(-24,-7,18)),(44581,(0,3,10),(-12,-11,12)),(58145,(0,8,9),(-8,-16,9)),
       (8245,(0,6,7),(-6,-6,-5)),(1865,(0,1,2),(-16,-9,-6)),(6305,(0,1,2),(-28,-21,-6)),(8321,(0,2,7),(-12,-2,3))]
import glob
for fn in glob.glob('qs_*.jsonl'):
    for l in open(fn):
        z=json.loads(l); cases.append((z['D'],tuple(z['A']),tuple(z['B'])))
tot=0; bad=0
for D,A,B in cases:
    fld,i0,lam=setup(D); X,ev=lattice(D,fld,i0,lam,A,B); d1=sum(x*x for x in A)
    for e,(k,vals) in zip(fld['edges'],ev):
        if e['Q']==1 or len(vals)<2: continue
        for p in factorint(e['Q']):
            if p==2 or D%p==0: continue
            tot+=1
            if legendre_symbol(d1%p,p)!=1: bad+=1; print('VIOLATION',D,A,B,e['Q'],p)
print('lattices',len(cases),'prime checks',tot,'violations',bad)
