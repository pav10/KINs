import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys,pickle
sys.path.insert(0,(_R + '/src'))
from rqf import QF, same_square_class
D,shape,cfgs,epsab=pickle.load(open(sys.argv[1],'rb')); eps=QF(D,*epsab)
A={str(c[1]):c for c in cfgs if c[0]=='A'}; C={str(c[1]):c for c in cfgs if c[0]=='C'}
for k in A:
    a=A[k]; c=C[k]
    va=[QF(D,*v) for v in a[4]]; vc=[eps*QF(D,*v) for v in c[4]]
    coinc=[(i,j) for i,x in enumerate(va) for j,y in enumerate(vc) if same_square_class(x,y)]
    print('split' if a[2] else 'NONSPLIT',k,'#A',len(va),'#C',len(vc),'coincidences',coinc, 'union',len(va)+len(vc)-len(coinc))
    if not a[2] and len(sys.argv)>2:
        for i,j in coinc: print('   ',va[i].a,va[i].b,'|',vc[j].a,vc[j].b)
