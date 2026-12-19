import json, glob, collections
recs=[json.loads(l) for f in sorted(["all.jsonl"]) for l in open(f) if l.startswith("{")]
print("fields",len(recs))
bad=[r for r in recs if r["t"]!=r["t_data"]]; print("t mismatch",len(bad))
print("t>rmax:",sum(r["t"]>r["rmax"] for r in recs),"t==rmax:",sum(r["t"]==r["rmax"] for r in recs))
print("onsail m>rF:",sum(r["onsail_viol"] for r in recs), " max onsail m:",collections.Counter(r["onsail_maxm"] for r in recs))
P=[p for r in recs for p in r["pts"]]
print("pp points",len(P),"gc!=1",sum(p["gc"]!=1 for p in P),"ad!=rF",sum(p["ad"]!=p["rF"] for p in P))
print("levels in (r,2r):",all(p["rF"]<p["L"]<2*p["rF"] for p in P))
print("m>rF (per-facet):",sum(p["m"]>p["rF"] for p in P), " m==rF:",sum(p["m"]==p["rF"] for p in P))
c=collections.Counter((p["rF"],p["m"]) for p in P); print("(rF,m) counts:",sorted(c.items()))
print("max m - ... m vs L-rF+1 violations:",sum(p["m"]>p["L"]-p["rF"]+1 for p in P))
# per field: count triangles levels set check
ok=True
for r in recs:
    pass
print("t hist vs rmax:",sorted(collections.Counter((r["t"],r["rmax"]) for r in recs).items()))
