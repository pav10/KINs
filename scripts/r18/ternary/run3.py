import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""S3 search: every classical tp ternary N with 3 distinct values on edge E_k contains a frame lattice
F = (O^3, alpha I + mu Y) (Y in Sym_3(Z), distinct diagonal) and lies in a maximal classical overlattice of F.
Usage: python3 run3.py D [k=0] [--all]  -> max s_sq over all (Y, maximal overlattice)."""
import sys, time, json
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import *
from indec import cf_list, convergents
import numpy as np

def edges_raw(D):
    _, _, s = cf_list(D, 2)
    cf, dl, s = cf_list(D, 4*s+16)
    cvs = convergents(cf, 4*s+13)
    al = [QF(D,1,0)] + [QF(D,p,0)+QF(D,q,0)*dl for (p,q) in cvs]
    E = []
    for i in range(0, 2*s, 2):
        a0, mu, a2 = al[i], al[i+1], al[i+2]
        d = a2 - a0
        u = d.a/mu.a if mu.a != 0 else d.b/mu.b
        E.append((a0, mu, int(u)))
    return s, E

def shapes(al, mu, u):
    a1, a2 = [float(x) for x in al.emb()]; m1, m2 = [float(x) for x in mu.emb()]
    out = []
    R = u + 1
    for d in itertools.combinations(range(0, u+1), 3):
        for y12 in range(0, R+1):
            for y13 in range(0, R+1):
                for y23 in range(-R, R+1):
                    Y = [[d[0], y12, y13], [y12, d[1], y23], [y13, y23, d[2]]]
                    Yn = np.array(Y, dtype=float); ev = np.linalg.eigvalsh(Yn)
                    if all(a1 + l*m1 > 1e-9 and a2 + l*m2 > 1e-9 for l in ev):
                        out.append(Y)
    return out

def main():
    D = int(sys.argv[1]); k = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    s, E = edges_raw(D); al, mu, u = E[k]
    print("D", D, "s", s, "edge", k, "alpha", al, "mu", mu, "u", u, "Q", -mu.norm(), flush=True)
    deltas = edge_deltas(D)
    Ys = shapes(al, mu, u)
    print("shapes", len(Ys), flush=True)
    best = 0; t0 = time.time(); hist = {}; skipped = 0; nl = 0
    for Y in Ys:
        G = [[al*(1 if i == j else 0) + mu*Y[i][j] for j in range(3)] for i in range(3)]
        G = [[QF(D, 0, 0) + x for x in r] for r in G]
        dt = check_classical_tp(G)
        Dm, ovs = all_max_overlattices(D, G)
        if ovs is None:
            skipped += 1; print("SKIP", Y, "N", Dm.N, flush=True); continue
        for gl in ovs:
            B = overlattice_basis(Dm, gl)
            cl, per = classes(D, G, basis=B, deltas=deltas)
            nl += 1
            c = len(cl); hist[c] = hist.get(c, 0) + 1
            # unimodular?  index^2 = N(det)
            idx2 = len(Dm.ospan(gl)) ** 2 if gl else 1
            uni = (idx2 == Dm.N)
            if c >= best or c >= 2*s + 1:
                print(c, "Y", Y, "N(det F)", Dm.N, "idx^2", idx2, "unimod" if uni else "", [len(v) for v in per], flush=True)
            best = max(best, c)
    print("DONE D", D, "edge", k, "best", best, "lattices", nl, "skipped", skipped, "hist", sorted(hist.items()), "time %.0f" % (time.time()-t0))
if __name__ == "__main__": main()
