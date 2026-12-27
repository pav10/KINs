import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import *
from run3 import edges_raw
from rqf import fundamental_unit
D = int(sys.argv[1]); k = int(sys.argv[2]); Y = json.loads(sys.argv[3])
s, E = edges_raw(D); al, mu, u = E[k]
eps, _ = fundamental_unit(D); print("eps", eps)
G = [[QF(D,0,0) + al*(1 if i == j else 0) + mu*Y[i][j] for j in range(3)] for i in range(3)]
Dm, ovs = all_max_overlattices(D, G)
deltas = edge_deltas(D)
for gl in ovs:
    B = overlattice_basis(Dm, gl)
    cl, per = classes(D, G, basis=B, deltas=deltas)
    print(len(cl), "idx", len(Dm.ospan(gl)))
    allv = []
    for j, vals in enumerate(per):
        print(" edge", j, vals)
        allv += vals
    # class partition
    parts = []
    for x in allv:
        for P in parts:
            if same_square_class(x, P[0]): P.append(x); break
        else: parts.append([x])
    print(" classes:", [P for P in parts if len(P) > 1])
