"""usage: cert_ov.py D a m i,mX [i,mX ...] [--one] [--full]"""
import sys, time
from aud import *
from sympy import factorint
args = [x for x in sys.argv[1:] if not x.startswith('--')]
one = '--one' in sys.argv; full = '--full' in sys.argv
D, a, m = int(args[0]), int(args[1]), int(args[2]); Xs = [tuple(map(int, x.split(','))) for x in args[3:]]
t0 = time.time(); f = factorint(D); print("D =", D, "factors", f, "squarefree", all(e == 1 for e in f.values()), round(time.time()-t0,1), "s")
th, cf, eps, edges = sail(D); s = len(cf); print("cf period", cf, "s", s)
assert eps.norm() == 1 and eps.totpos()
al, mu = edges[1][0], edges[1][1]
Delta = D if D % 4 == 1 else 4 * D
blocks = []
for (i, mX) in Xs:
    assert mX * mX == 1 + i * (a - i)
    G = [[al + i * mu, mX * mu], [mX * mu, al + (a - i) * mu]]
    tp, dt = leading_minors_totpos(G); print("X", (i, mX), "tot.pos.def", tp, "det == m^2 eps:", dt == m * m * eps)
    gens = free_gens(th, 2)
    if m > 1:
        w1, w2 = (-G[0][1], G[0][0]), (G[1][1], -G[0][1]); ok = False
        for (x, y) in [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2)]:
            w = (w1[0] * x + w2[0] * y, w1[1] * x + w2[1] * y)
            wm = tuple(z * F(1, m) for z in w)
            basis = zbasis(gens + [wm, tuple(th * z for z in wm)], th, 2)
            assert all(isint(bform(G, u, v), th) for u in basis for v in basis)
            if trace_det(G, basis) == Delta**2: ok = True; print("  w = x w1 + y w2 with", (x, y)); break
        assert ok, "no unimodular overlattice found"
    else:
        basis = zbasis(gens, th, 2)
    td = trace_det(G, basis); print("  det(Tr B) =", td, " Delta^2 =", Delta**2, "-> unimodular" if td == Delta**2 else "-> NOT unimodular",
          "; contains O^2:", all(any(True for _ in [0]) for _ in [0]))
    blocks.append((G, basis))
if one: blocks.append(([[K(1)]], [(K(1),), (th,)]))
allv = []; per_tot = [0] * s
for G, basis in blocks:
    t1 = time.time(); per = enumerate_values(G, basis, edges, th)
    vals = [v for p in per for v in p]
    print("  block rank", len(G), "per-edge", [len(p) for p in per], "classes", len(classes(vals)), round(time.time()-t1,1), "s")
    allv += vals; per_tot = [x + len(p) for x, p in zip(per_tot, per)]
print("SUM via D1: per-edge", per_tot, "values", len(set(allv)), "classes", len(classes(allv)))
if full:
    R = sum(len(G) for G, _ in blocks); Gs = [[K(0)] * R for _ in range(R)]; bas = []; off = 0
    for G, b in blocks:
        k = len(G)
        for x in range(k):
            for y in range(k): Gs[off + x][off + y] = G[x][y]
        for v in b: bas.append(tuple([K(0)] * off + list(v) + [K(0)] * (R - off - k)))
        off += k
    t1 = time.time(); per = enumerate_values(Gs, bas, edges, th); vals = [v for p in per for v in p]
    print("FULL rank", R, "enumeration: per-edge", [len(p) for p in per], "classes", len(classes(vals)), round(time.time()-t1,1), "s")
