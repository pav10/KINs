import sys, time
from aud import *
from sympy import factorint
D = int(sys.argv[1]); a = int(sys.argv[2]); Xs = [tuple(map(int, x.split(','))) for x in sys.argv[3:]]
f = factorint(D); print("D =", D, "factors", f, "squarefree", all(e == 1 for e in f.values()))
th, cf, eps, edges = sail(D); s = len(cf); print("cf period", cf, "s", s, "N(eps)", eps.norm())
assert eps.norm() == 1 and eps.totpos()
al, mu = edges[1][0], edges[1][1]
gens = free_gens(th, 2)
allv = []; per_tot = [0] * s
for (i, m) in Xs:
    assert m * m == 1 + i * (a - i)
    G = [[al + i * mu, m * mu], [m * mu, al + (a - i) * mu]]
    tp, dt = leading_minors_totpos(G); print("X", (i, m), "tot.pos.def", tp, "det == eps:", dt == eps, "N(det)", dt.norm())
    basis = zbasis(gens, th, 2)
    t0 = time.time(); per = enumerate_values(G, basis, edges, th)
    vals = [v for p in per for v in p]
    print("  per-edge", [len(p) for p in per], "values", len(vals), "classes", len(classes(vals)), round(time.time() - t0, 1), "s")
    allv += vals; per_tot = [x + len(p) for x, p in zip(per_tot, per)]
print("SUM (D1): per-edge", per_tot, "distinct values", len(set(allv)), "classes", len(classes(allv)))
print("with <1>: classes of first block + 1:", len(classes([K(1)] + allv[:len(allv)//2])) if len(Xs) else None)
