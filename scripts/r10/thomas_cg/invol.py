import sys
from model import model
for a in map(int, sys.argv[1:]):
    out, D = model(a, want_bnf=True); info = D['info']
    idx = lambda c, v: v*a + c
    for s in range(a-4, a+8):
        tot = hit = 0
        for c in range(a):
            for v in range(a+3):
                w = s - v
                if not (0 <= w <= a+2) or w <= v: continue
                n1, S1 = info[idx(c, v)]; n2, S2 = info[idx(c, w)]
                if n1 or n2: continue
                tot += 1; hit += bool(S1 & S2)
        print(a, 'v+v\'=', s, 'pairs (both norms)', tot, 'same class', hit)
