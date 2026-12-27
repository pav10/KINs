import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""complete S3 search over a list of fields: for every window edge (mod sigma) with u_E >= 2 run the full
(Y, maximal overlattice) enumeration.  prints per field the max and whether it is complete."""
import sys, time
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import *
from run3 import edges_raw, shapes
def best_edge(D, k, deltas):
    s, E = edges_raw(D); al, mu, u = E[k]
    best = 0; wit = None; sk = 0
    for Y in shapes(al, mu, u):
        G = [[QF(D, 0, 0) + al*(1 if i == j else 0) + mu*Y[i][j] for j in range(3)] for i in range(3)]
        Dm, ovs = all_max_overlattices(D, G)
        if ovs is None: sk += 1; continue
        for gl in ovs:
            B = overlattice_basis(Dm, gl)
            cl, per = classes(D, G, basis=B, deltas=deltas)
            if len(cl) > best: best = len(cl); wit = (Y, len(Dm.ospan(gl))**2 == Dm.N, [len(v) for v in per])
    return best, wit, sk
if __name__ == "__main__":
    umax = int(sys.argv[1]); Ds = [int(x) for x in sys.argv[2:]]
    for D in Ds:
        t0 = time.time(); s, E = edges_raw(D); deltas = edge_deltas(D)
        h = s // 2; ks = [k for k in range(h) if k <= h - 1 - k]
        lens = [E[k][2] for k in range(h)]
        if max(lens[k] for k in ks) > umax: print("D", D, "s", s, "lens", lens, "TOO LONG", flush=True); continue
        res = {}
        tot = 0; skt = 0
        for k in ks:
            if E[k][2] < 2: res[k] = None; continue
            b, w, sk = best_edge(D, k, deltas); res[k] = (b, w); tot = max(tot, b); skt += sk
        print("D", D, "s", s, "lens", lens, "best", tot, "2s+1=", 2*s+1, "skipped", skt, res, "%.0fs" % (time.time()-t0), flush=True)
