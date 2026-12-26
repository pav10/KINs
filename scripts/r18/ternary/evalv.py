import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json, time
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import *
from run3 import edges_raw
def evalY(D, k, Y, verbose=True):
    s, E = edges_raw(D); al, mu, u = E[k]
    G = [[QF(D,0,0) + al*(1 if i == j else 0) + mu*Y[i][j] for j in range(3)] for i in range(3)]
    check_classical_tp(G)
    Dm, ovs = all_max_overlattices(D, G)
    if ovs is None: print("SKIP"); return None
    deltas = edge_deltas(D); best = 0; res = []
    for gl in ovs:
        B = overlattice_basis(Dm, gl)
        cl, per = classes(D, G, basis=B, deltas=deltas)
        idx = len(Dm.ospan(gl)) if gl else 1
        res.append((len(cl), idx*idx == Dm.N, [len(v) for v in per]))
        if verbose: print(" ", D, k, Y, "classes", len(cl), "unimod", idx*idx == Dm.N, [len(v) for v in per], flush=True)
        best = max(best, len(cl))
    return best, res
if __name__ == "__main__":
    D = int(sys.argv[1]); k = int(sys.argv[2]); v = json.loads(sys.argv[3])
    Y = [[v[i]*v[j] for j in range(3)] for i in range(3)]
    evalY(D, k, Y)
