import sys, json
from collections import defaultdict, Counter
from model import model
for a in map(int, sys.argv[1:]):
    out, D = model(a, want_bnf=True)
    U = D['U'][()]
    byc = defaultdict(set); tot = 0
    for X, S in U.items():
        tot += len(S)
        for c in S: byc[c].add(X)
    h = Counter(len(s) for s in byc.values())
    # target square classes that are norms (n0 = O) and multiplicities
    print(json.dumps(dict(a=a, hE=out['hE'], hK=out['hK'], kappa=out['kappa'], norm_sqclasses=len(U), sum_n=tot, classes_hit=len(byc), hist=dict(sorted(h.items())))), flush=True)
