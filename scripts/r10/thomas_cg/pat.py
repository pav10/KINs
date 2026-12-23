import sys
from collections import defaultdict
from model import model, th, pari
for a in map(int, sys.argv[1:]):
    out, D = model(a, want_bnf=True)
    U, cls, info, I = D['U'], D['cls'], D['info'], D['I']
    nI = len(I); K = D['K']
    d = U[()]
    byc = defaultdict(set)
    for X, S in d.items():
        for c in S: byc[c].add(X)
    m = max(len(s) for s in byc.values())
    tops = [c for c, s in byc.items() if len(s) == m]
    print('a', a, 'max', m, '#top classes', len(tops))
    for c in tops[:4]:
        mem = []
        for i in range(2*nI):
            if cls[i] in byc[c] and c in info[i % nI][1] and info[i%nI][0]==():
                k = i % nI; v, cc = divmod(k, a)
                mem.append((('rho' if i>=nI else '1'), cc, v, int(pari.norm(I[k]))))
        print('  class', c, sorted(mem, key=lambda t:(t[1],t[2],t[0])))
