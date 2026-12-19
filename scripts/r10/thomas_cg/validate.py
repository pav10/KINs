import sys, pickle, time, json
from collections import Counter, defaultdict
from model import model, th, pari
a = int(sys.argv[1])
out, D = model(a, want_bnf=True)
K, cls, U = D['K'], D['cls'], D['U']
fam = set()
for n0, d in U.items():
    byc = defaultdict(set)
    for X, S in d.items():
        for c in S: byc[c].add(X)
    for c, s in byc.items(): fam.add(frozenset(s))
fam.add(frozenset())
res = pickle.load(open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r9", "thomas", f"full7_{a}.pkl"), 'rb'))
elts = D['elts']; rho = K.rho
detc = {}
t0 = time.time()
stat = Counter(); maxrho = 0; maxother = 0; bad = []
for r in res:
    s, nd, i, j, g, fl, rep = r
    key = (i, j, g)
    if key not in detc:
        gg = pari.Mod(pari(g), K.pol); d = elts[i]*elts[j] - gg*gg
        detc[key] = 'rho' if K.issq(d*rho) else ('1' if K.issq(d) else 'other')
    dc = detc[key]
    SM = frozenset(cls[x] for x in rep)
    assert len(SM) == s
    if dc == 'rho':
        ok = SM in fam
        stat[('rho', ok)] += 1; maxrho = max(maxrho, s)
        if not ok and len(bad) < 5: bad.append(r)
    else:
        stat[dc] += 1; maxother = max(maxother, s)
print(json.dumps(dict(a=a, model_max=out['max_all'], max_detrho=maxrho, max_other=maxother,
      stat={str(k): v for k, v in stat.items()}, frames=len(detc), bad=[str(b) for b in bad], t=round(time.time()-t0))), flush=True)
