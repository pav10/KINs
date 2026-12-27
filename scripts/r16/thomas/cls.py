import json, sys
from collections import Counter
def load(a): return json.load(open('pairsx_%d.json'%a))['pairs']
for a in map(int, sys.argv[1:]):
    P = load(a); c = Counter(); rest = []
    for d, a1, a1p, b1, a2, a2p, b2, g in P:
        if (a1, a1p, b1) == (a2, a2p, b2): c['self'] += 1; continue
        if tuple(d) == (0, 2*a, 2): c['famA'] += 1; continue
        vals = {tuple(a1), tuple(a1p), tuple(a2), tuple(a2p)}
        if len(vals) < 4: c['repeatval'] += 1; continue
        c['rest'] += 1; rest.append((d, a1, a1p, b1, a2, a2p, b2, g))
    print(a, dict(c))
    for r in rest[:40]: print('  ', r)
