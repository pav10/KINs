import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""print the representing vectors (in K^3 coordinates of N_v's basis e_i) of the values on every edge."""
import sys
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import *
from run3 import edges_raw
from tern import bform
from lattice import lll_gram, enum_short
from rqf import fundamental_unit
def vecs(D, G, basis):
    deltas = edge_deltas(D); n = 6; out = []
    Bm = [[bform(G, basis[a], basis[b]) for b in range(n)] for a in range(n)]
    for dl in deltas:
        T = [[int((dl*Bm[a][b]).trace()) for b in range(n)] for a in range(n)]
        Tr, U = lll_gram(T); L = []
        for nv, wv in enum_short(Tr, 1):
            if nv != 1: continue
            c = [sum(wv[i]*U[i][j] for i in range(n)) for j in range(n)]
            vec = [QF(D,0,0)]*3
            for a in range(n):
                if c[a]: vec = [vec[k] + basis[a][k]*c[a] for k in range(3)]
            L.append((bform(G, vec, vec), vec))
        out.append((dl, L))
    return out
if __name__ == "__main__":
    D = int(sys.argv[1]); v = eval(sys.argv[2])
    s, E = edges_raw(D); al, mu, u = E[0]
    Y = [[v[i]*v[j] for j in range(3)] for i in range(3)]
    G = [[QF(D,0,0) + al*(1 if i == j else 0) + mu*Y[i][j] for j in range(3)] for i in range(3)]
    Dm, ovs = all_max_overlattices(D, G)
    eps, _ = fundamental_unit(D); mup = mu.conj()
    print("mu", mu, "mu'", mup, "eps", eps)
    for gl in ovs[:1]:
        B = overlattice_basis(Dm, gl)
        for dl, L in vecs(D, G, B):
            print("edge delta", dl)
            for val, vec in L:
                print("   val", val, " vec", vec, " vec*mu'", [x*mup for x in vec])
