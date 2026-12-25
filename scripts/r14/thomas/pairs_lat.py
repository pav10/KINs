"""For every cone-0 domino pair {v, v+d}, {w, w+d} (common d, p(v,w) = 0) found by dom.py, build L = O v + O w + O d,
all its maximal classical overlattices, and count the targets (square classes) of both cones.
Rationale (proofs.txt, Lemma P): every lattice with N_2 >= 11 contains, in its big cone (after Q -> uQ if needed), such a
pair; hence max over these overlattices of tau_0 + tau_1 >= N_2(K_a) whenever N_2(K_a) >= 11."""
import sys, os, time, json
R = __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..')
for p in ("r11/edges", "r11/thomas", "r9/thomas", "r11/sporadic", "r12/s34", "r12/visibility", "r12/thomas"):
    sys.path.append(os.path.join(R, p))
sys.path.append(os.path.join(R, '..', 'src'))
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import th
from th import pari
from vecs import cone_vectors
from scan_ec import classes
import dom

def run(a, limit=3000, verbose=True):
    K = th.Field(a); rho = K.rho; phi = a - rho; theta = rho*(rho - a)
    def el(x): return x[0] + x[1]*phi + x[2]*theta
    dom.PAIRS.clear(); cfgs, st = dom.enumerate_configs(a)
    print('a', a, 'domino stats', st, flush=True)
    seen = set(); res = []; nl = 0; skipped = 0
    for r in dom.PAIRS:
        d, a1, a1p, b1, a2, a2p, b2, g = r
        key = (d, frozenset([(a1, a1p, b1), (a2, a2p, b2)]), g)
        if key in seen: continue
        seen.add(key)
        al1, de, be1, al2, be2, ga = el(a1), el(d), el(b1), el(a2), el(b2), el(g)
        D1 = al1*de - be1**2
        if D1 == 0:
            # use basis (v, w) if possible
            D2 = al1*al2 - ga**2
            assert D2 != 0
            G = [[al1, ga], [ga, al2]]
            # d = x v + y w : G (x,y) = (be1, be2)
            det = D2; x = (al2*be1 - ga*be2)/det; y = (al1*be2 - ga*be1)/det
            gens = [[1, 0], [0, 1], [x, y]]
        else:
            G = [[al1, be1], [be1, de]]
            det = D1; x = (de*ga - be1*be2)/det; y = (al1*be2 - be1*ga)/det
            gens = [[1, 0], [0, 1], [x, y]]
        vecs = []
        for gv in gens:
            for i in range(3):
                vecs.append(th.vec_coords(K, [pari.Mod(rho**i*gv[0], K.pol), pari.Mod(rho**i*gv[1], K.pol)]))
        cb = th.zspan_hnf(K, vecs)
        L0 = th.lattice_from_cbasis(K, G, cb)
        assert L0.classical, ('not classical', r)
        nd = int(pari.norm(G[0][0]*G[1][1] - G[0][1]**2))
        ml, ns = th.maximal_overlattices(K, G, cb, limit=limit)
        if ns >= limit: skipped += 1
        best = None
        for cbm, sk in ml:
            if sk: skipped += 1
            L = th.lattice_from_cbasis(K, G, cbm); nl += 1
            o0, _ = cone_vectors(K, L, 0); o1, _ = cone_vectors(K, L, 1)
            t0 = sorted({(0, m, n) for m, n, _ in o0}); t1 = sorted({(1, m, n) for m, n, _ in o1})
            c0 = classes(K, t0); c1 = classes(K, t1); tot = classes(K, t0 + t1)
            rec = (tot, c0, c1, len(o0), len(o1))
            if best is None or rec > best[0]: best = (rec, t0, t1, [[str(z) for z in v] for v in cbm])
        res.append((best[0], r, best[1], best[2], best[3]))
    res.sort(key=lambda z: z[0], reverse=True)
    mx = res[0][0] if res else None
    print('a', a, 'pairs', len(seen), 'overlattices', nl, 'skipped', skipped, 'max (total, cone0, cone1, #vec0, #vec1)', mx, flush=True)
    for z in res[:3]: print('   ', z[0], z[1], z[2], z[3], flush=True)
    return res

if __name__ == '__main__':
    out = {}
    for a in map(int, sys.argv[1:]):
        if not dom.good(a): continue
        t0 = time.time(); res = run(a)
        print('  time', round(time.time() - t0, 1), flush=True)
        with open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), f"pl_{a}.json"), 'w') as fh:
            json.dump([[list(z[0]), z[1], z[2], z[3], z[4]] for z in res], fh)
