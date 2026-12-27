import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
R=(_R + '')
for p in (R+'/src',R+'/scripts/r18/ternary',R+'/scripts/r15/rank',R+'/scripts/r19/ternary'):
    sys.path.insert(0,p)
from rqf import QF
from run3 import edges_raw
from tern import classes
D=int(sys.argv[1]); M=eval(sys.argv[2])
s,E=edges_raw(D); print("s",s,"edges",[e[2] for e in E])
al,mu,u=E[1]; z=QF(D,0,0)
Y=[[M[i][j]-(1 if i==j else 0) for j in range(3)] for i in range(3)]
G=[[(al if i==j else z)+mu*Y[i][j] for j in range(3)] for i in range(3)]
cl,per=classes(D,G); print("M",M,"classes",len(cl),"per-edge",[len(p) for p in per])
