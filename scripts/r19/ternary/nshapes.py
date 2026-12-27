import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, time
sys.path.insert(0,(_R + '/scripts/r18/ternary'))
from run3 import edges_raw, shapes
D=int(sys.argv[1]); k=int(sys.argv[2])
s,E=edges_raw(D); al,mu,u=E[k]
t=time.time(); Ys=shapes(al,mu,u); print(D,k,u,len(Ys),"%.0fs"%(time.time()-t))
