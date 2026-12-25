import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Capacity test for the non-self, non-family-A, distinct-value domino pairs: build L = Ov+Ow+Od and list cone-0 targets."""
import sys, os, json
R = _R+'/scripts'
for p in ("r11/edges", "r11/thomas", "r9/thomas", "r11/sporadic", "r12/s34", "r12/visibility", "r12/thomas", "r14/thomas", "r15/thomas"):
    sys.path.append(os.path.join(R, p))
sys.path.append(os.path.join(R, '..', 'src'))
import th
from th import pari
from vecs import cone_vectors
from scan_ec import classes

def pairlattice(K, a, r):
    rho = K.rho; phi = a - rho; theta = rho*(rho - a)
    el = lambda x: x[0] + x[1]*phi + x[2]*theta
    d, a1, a1p, b1, a2, a2p, b2, g = r
    al1, de, be1, al2, be2, ga = el(a1), el(d), el(b1), el(a2), el(b2), el(g)
    D1 = al1*de - be1**2
    if D1 == 0:
        D2 = al1*al2 - ga**2; G = [[al1, ga], [ga, al2]]
        x = (al2*be1 - ga*be2)/D2; y = (al1*be2 - ga*be1)/D2
    else:
        G = [[al1, be1], [be1, de]]
        x = (de*ga - be1*be2)/D1; y = (al1*be2 - be1*ga)/D1
    gens = [[1, 0], [0, 1], [x, y]]
    vecs = []
    for gv in gens:
        for i in range(3):
            vecs.append(th.vec_coords(K, [pari.Mod(rho**i*gv[0], K.pol), pari.Mod(rho**i*gv[1], K.pol)]))
    cb = th.zspan_hnf(K, vecs)
    return G, cb, th.lattice_from_cbasis(K, G, cb)

def rest_pairs(a):
    P = json.load(open('pairsx_%d.json' % a))['pairs']; out = []
    for d, a1, a1p, b1, a2, a2p, b2, g in P:
        if (a1, a1p, b1) == (a2, a2p, b2): continue
        if tuple(d) == (0, 2*a, 2): continue
        if len({tuple(a1), tuple(a1p), tuple(a2), tuple(a2p)}) < 4: continue
        out.append((d, a1, a1p, b1, a2, a2p, b2, g))
    return out

if __name__ == '__main__':
    for a in map(int, sys.argv[1:]):
        K = th.Field(a); res = []
        for r in rest_pairs(a):
            G, cb, L = pairlattice(K, a, r)
            o0, _ = cone_vectors(K, L, 0); o1, _ = cone_vectors(K, L, 1)
            t0 = sorted({(0, m, n) for m, n, _ in o0})
            c0 = classes(K, t0)
            # square classes of the four pair values
            vals = [(0, x[1], x[2]) for x in (r[1], r[2], r[4], r[5])]
            c4 = classes(K, vals)
            res.append((len(o0) - c0, len(o0), c0, len(o1), c4, r))
            print(a, 'excess', len(o0) - c0, '#V0', len(o0), 'cls0', c0, '#V1', len(o1), 'cls4', c4, r, flush=True)
