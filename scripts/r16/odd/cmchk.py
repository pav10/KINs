import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# CERTIFIED check of Thm CM: for unimodular quaternion lattices, det(Gram of two K-independent vectors) is in |A|^2 K^2,
# and NOT in K^2 when 1 < |A|^2 < D.
import sys
sys.path.insert(0,_R+'/scripts/r12/s34'); sys.path.insert(0,_R+'/src')
from unimod import *
from cert_uni import Bval
from rqf import QF, same_square_class
cases=[(24701,(0,1,4),(-6,-29,24)),(35113,(0,1,6),(-24,-7,18)),(44581,(0,3,10),(-12,-11,12)),(58145,(0,8,9),(-8,-16,9)),
       (8245,(0,6,7),(-6,-6,-5)),(1865,(0,1,2),(-16,-9,-6)),(6305,(0,1,2),(-28,-21,-6)),(8321,(0,2,7),(-12,-2,3))]
for D,A,B in cases:
    fld,i0,lam=setup(D); X,ev=lattice(D,fld,i0,lam,A,B)
    E=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    Bm=[[Bval(fld,i0,X,E[i],E[j]) for j in range(4)] for i in range(4)]
    d1=sum(x*x for x in A); ok=True; nsq=True
    for i in range(4):
        for j in range(i+1,4):
            det=Bm[i][i]*Bm[j][j]-Bm[i][j]*Bm[i][j]
            if det.norm()==0: continue
            ok &= same_square_class(det, QF(D,d1,0))
            nsq &= not same_square_class(det, QF(D,1,0))
    print(D,A,'d1=',d1,'det in d1*K^2:',ok,' det not a square:',nsq)
