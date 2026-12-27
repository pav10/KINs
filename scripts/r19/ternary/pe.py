import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0,(_R + '/src')); sys.path.insert(0,(_R + '/scripts/r18/ternary')); sys.path.insert(0,(_R + '/scripts/r15/rank'))
from rqf import QF
from lattice import edge_deltas
from run3 import edges_raw
from tern import omega
def pvecs(D):
    s,E=edges_raw(D); dl=edge_deltas(D); w=omega(D)
    out=[]
    for (al,mu,u),d in zip(E,dl):
        out.append(((d).trace(), (d*w).trace(), (d*al).trace(), (d*mu).trace(), u))
    return s,E,out
if __name__=="__main__":
    D=int(sys.argv[1]); s,E,out=pvecs(D)
    for e,o in zip(E,out): print(e,o)
