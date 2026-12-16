import json, collections, statistics
q = json.load(open("upq.json"))
R = [json.loads(l) for f in ["fac_00.jsonl","fac_01.jsonl","fac_02.jsonl","fac_03.jsonl"] for l in open(f)]
# q keyed by label: duplicate labels? use coeffs-free: check uniqueness
labs = collections.Counter(r["label"] for r in R); print("dup labels", [l for l,c in labs.items() if c>1])
rows=[]
for r in R:
    Q = q[r["label"]]; F = r["facets"]; nf = len(F)
    f = nf*Q
    assert sum(x["I"] for x in F) - sum(x["W"] for x in F) + 0 >= 0
    # Kala-Man identity check: iota = sum (r - 1/2) A  (needs W double counting; just report)
    km = sum((x["r"]-0.5)*x["A"] for x in F)
    b2 = Q*sum((2*(3-x["rho"]) if x["r"]==1 else min(63, x["I"])) for x in F)
    b2u = Q*sum((2*(3-x["rho"]) if x["r"]==1 else 63) for x in F)
    triv = r["iota"]*Q
    rows.append(dict(disc=r["disc"], nf=nf, Q=Q, f=f, n1=sum(x["r"]==1 for x in F), iota=r["iota"], km=km,
                     triv=triv, b2=b2, b2u=b2u, rmax=max(x["r"] for x in F), maxI=max(x["I"] for x in F)))
print("Kala-Man identity iota == sum(r-1/2)A:", all(abs(x["iota"]-x["km"])<1e-9 for x in rows))
print("facets mod U+: dist", sorted(collections.Counter(x["nf"] for x in rows).items())[:30])
print("f(K)=#facets mod O^x2: max", max(x["f"] for x in rows), "mean", round(statistics.mean(x["f"] for x in rows),2))
print("#fields with all facets r=1? ", sum(x["n1"]==x["nf"] for x in rows))
print("share of r=1 facets", round(sum(x["n1"] for x in rows)/sum(x["nf"] for x in rows),3))
print("b2 (refined) < triv :", sum(x["b2"]<x["triv"] for x in rows), " b2u<triv:", sum(x["b2u"]<x["triv"] for x in rows))
for lo,hi in [(0,2000),(2000,5000),(5000,10000),(10000,20001)]:
    s=[x for x in rows if lo<=x["disc"]<hi]
    print(lo,hi,len(s),"mean nf",round(statistics.mean(x["nf"] for x in s),2),"max nf",max(x["nf"] for x in s),
          "mean iota*q",round(statistics.mean(x["triv"] for x in s),1),"mean b2u",round(statistics.mean(x["b2u"] for x in s),1),
          "max iota/nf",round(max(x["iota"]/x["nf"] for x in s),1))
print("max over fields of max_F #I_F:", max(x["maxI"] for x in rows))
top=sorted(rows,key=lambda x:-x["iota"]/x["nf"])[:6]; print([(x["disc"],x["nf"],x["iota"],x["rmax"],x["b2"],x["triv"]) for x in top])
