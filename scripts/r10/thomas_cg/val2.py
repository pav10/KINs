import sys, pickle, json
from collections import defaultdict
from model import model, th, pari
a = int(sys.argv[1])
out, D = model(a, want_bnf=True)
K, cls, U, elts = D['K'], D['cls'], D['U'], D['elts']
fam = set()
for n0, d in U.items():
    byc = defaultdict(set)
    for X, S in d.items():
        for c in S: byc[c].add(X)
    for c, s in byc.items(): fam.add(frozenset(s))
if a == 6:
    res = pickle.load(open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r9", "thomas", "full_6.pkl"),'rb'))
    m = 0
    for r in res:
        s, nd, i, j, g = r[:5]
        if s <= m: continue
        gg = pari.Mod(pari(g), K.pol); d = elts[i]*elts[j]-gg*gg
        if K.issq(d*K.rho): m = s
    print(json.dumps(dict(a=a, model_max=out['max_all'], max_detrho_full6=m))); sys.exit()
res = pickle.load(open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r9", "thomas", f"full7_{a}.pkl"),'rb'))
seen = set(frozenset(cls[x] for x in r[6]) for r in res)
print(json.dumps(dict(a=a, nfam=len(fam), realized=len(fam & seen))))
