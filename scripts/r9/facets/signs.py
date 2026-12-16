import json, cypari2
pari = cypari2.Pari(); pari.allocatemem(5*10**8)
out = {}
for l in open(__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'data', 'r7_cubic_fields.jsonl')):
    d = json.loads(l); pol = pari.Pol(list(reversed(d["coeffs"])))
    bnf = pari.bnfinit(pol, 1)
    S = pari.bnfsignunit(bnf)          # columns: signs of fundamental units
    rows = [[0]*3 for _ in range(3)]
    M = [[1, 1, 1]] + [[1 if int(S[i, j]) < 0 else 0 for i in range(3)] for j in range(2)]
    rk = int(pari.matrank(pari.matrix(3, 3, [x for r in M for x in r]) * pari.Mod(1, 2)))
    out[d["label"]] = 2 ** (3 - rk)
json.dump(out, open("upq.json", "w")); import collections; print(collections.Counter(out.values()))
