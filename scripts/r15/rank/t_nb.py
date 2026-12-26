"""EXPLORATION: P-neighbour BFS in the genus of the unimodular ternary M_X ⊥ <g>.
Outcome: any neighbour with classes > 2s+1 = genuinely ternary gain over binary+1.
Usage: t_nb.py D a i m g(=1|eps) depth primes(comma)"""
import sys, json, time
from fieldrun import *
from neighbors import *
D, a, i, m = map(int, sys.argv[1:5]); gname = sys.argv[5]; depth = int(sys.argv[6]); ps = [int(x) for x in sys.argv[7].split(',')]
R = run_edge(D); al, mu = R['al'], R['mu']; s = R['s']
G2 = frameG(D, al, mu, a, i, m)
eps = R['fld'].get('eps') if isinstance(R['fld'], dict) else None
from rqf import fundamental_unit
e0, _ = fundamental_unit(D)
g = QF(D, 1, 0) if gname == '1' else (e0 if e0.is_tot_pos() else e0 * e0)
G = diag_sum(G2, [[g]])
deltas = edge_deltas(D)
basis = free_basis(D, 3)
cl, per = classes(D, G, basis, deltas)
print('start', len(cl), [len(v) for v in per], 's=', s, flush=True)
SP = split_primes(D, ps); print('split', SP, flush=True)
frontier = [basis]; seen = set(); best = len(cl); allrec = []
for dep in range(depth):
    nxt = []
    for B in frontier:
        for (p, c, cb) in SP:
            for NB in neighbours_fast(D, G, B, p, c, cb):
                key = tuple(tuple((t.a, t.b) for t in v) for v in NB)
                if key in seen: continue
                seen.add(key)
                assert is_classical(G, NB)
                cl, per = classes(D, G, NB, deltas)
                rec = dict(depth=dep + 1, p=p, classes=len(cl), per=[len(v) for v in per])
                allrec.append(rec); nxt.append(NB)
                if len(cl) > best or len(cl) >= 2 * s + 1:
                    best = max(best, len(cl)); print(rec, flush=True)
    frontier = nxt
    from collections import Counter
    print('depth', dep + 1, 'lattices', len(seen), Counter(r['classes'] for r in allrec), flush=True)
