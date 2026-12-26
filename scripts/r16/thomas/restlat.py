"""Overlattice certificate restricted to the 'rest' pairs (Lemma B, proofs.txt): for every cone-0 domino pair whose four
values are pairwise distinct and whose delta != 2 phi^2 (self-pairs have repeated values), build L = O v + O w + O d, all
maximal classical overlattices (th.maximal_overlattices), and tau_0 + tau_1 (number of square classes of all targets).
Input: pairsx_A.json from domx.enumerate_pairs (exact). Output: restlat_A.json, one line of log per a."""
import sys, os, json, time
from cap import pairlattice, rest_pairs, th, pari, cone_vectors, classes
def run(a, limit=3000):
    K = th.Field(a); R = rest_pairs(a)
    seenL = set(); res = []; nl = 0; skipped = 0
    for r in R:
        G, cb, L0 = pairlattice(K, a, r)
        assert L0.classical
        key = (str(G), str(cb))
        # canonical key: HNF basis of L in coordinates of the (v, d)-frame is frame dependent; use the 4 values + delta
        k2 = (tuple(r[0]), frozenset([tuple(r[1]), tuple(r[2]), tuple(r[4]), tuple(r[5])]))
        seenL.add(k2)
        ml, ns = th.maximal_overlattices(K, G, cb, limit=limit)
        if ns >= limit: skipped += 1
        best = None
        for cbm, sk in ml:
            if sk: skipped += 1
            L = th.lattice_from_cbasis(K, G, cbm); nl += 1
            o0, _ = cone_vectors(K, L, 0); o1, _ = cone_vectors(K, L, 1)
            t0 = sorted({(0, m, n) for m, n, _ in o0}); t1 = sorted({(1, m, n) for m, n, _ in o1})
            rec = (classes(K, t0 + t1), classes(K, t0), classes(K, t1), len(o0), len(o1))
            if best is None or rec > best[0]: best = (rec, t0, t1)
        res.append((best[0], r, best[1], best[2]))
    res.sort(key=lambda z: z[0], reverse=True)
    return res, len(R), len(seenL), nl, skipped
if __name__ == '__main__':
    for a in map(int, sys.argv[1:]):
        t0 = time.time(); res, nR, nC, nl, sk = run(a)
        print('a', a, 'restpairs', nR, 'configs', nC, 'overlattices', nl, 'skipped', sk, 'max', res[0][0] if res else None,
              'time', round(time.time()-t0, 1), flush=True)
        for z in res[:2]: print('   ', z[0], z[1], z[2], z[3], flush=True)
        json.dump([[list(z[0]), z[1], z[2], z[3]] for z in res], open('restlat_%d.json' % a, 'w'))
