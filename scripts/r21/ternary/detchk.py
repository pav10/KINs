import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
R=(_R + '')
for p in (R+'/src',R+'/scripts/r18/ternary',R+'/scripts/r15/rank',R+'/scripts/r19/ternary'):
    sys.path.insert(0,p)
from rqf import QF
from run3 import edges_raw
from tern import classes, same_square_class
D=int(sys.argv[1]); n=int(sys.argv[2]); u3=int(sys.argv[3]); u2=1
s,E=edges_raw(D); z=QF(D,0,0); one=QF(D,1,0)
al0,mu0,_=E[0]; b1,mu1,_=E[1]
Dch=b1*b1+mu1*b1*u3-mu1*mu1*(u3//u2)
def det3(G):
    return (G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])-G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])+G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0]))
for X in eval(sys.argv[4]):
    Y=[[(n if i==j else 0)-X[i][j] for j in range(3)] for i in range(3)]
    G=[[(al0 if i==j else z)+mu0*Y[i][j] for j in range(3)] for i in range(3)]
    cl,per=classes(D,G)
    d=det3(G); vals=[v for p in per for v in p]
    print(X,"N(det)",d.norm() if hasattr(d,'norm') else None)
    print("  det ~ v*Dch for v in window:",[same_square_class(d,v*Dch) for v in vals])
    print("  det ~ v for v in window:",[same_square_class(d,v) for v in vals])
    print("  det ~ Dch, det~1:",same_square_class(d,Dch),same_square_class(d,one))
