#!/usr/bin/env python3
import os
"""Theorem C.1 in degree 3: per facet (integer distance 1) functional delta, rho = max_p dim_Fp O/(delta*diff + pO);
classical rank-r M represents <= r(3 - rho) points of the facet (3r if delta*diff = O).
Universal classical rank r needs #lattice_points(F) <= that bound for every d=1 facet F.
Usage: cubic_rho.py in.jsonl out.jsonl"""
import sys, json
sys.path.insert(0, os.environ.get("SAILS_PATH", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "sails")))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9, silent=True)
from sails.compute import compute_field
inp, out = sys.argv[1], sys.argv[2]
fo = open(out, "w")
for line in open(inp):
    r = json.loads(line)
    res = compute_field(r["coeffs"], label=r["label"], tp_only=True)
    K = res.K
    nf = pari.nfinit(K.pol)
    zk = [pari.Mod(b, K.pol) for b in K.zk]
    n = 3
    T = pari.matrix(n, n, [pari.trace(a * b) for a in zk for b in zk])
    Ti = T ** -1
    dual = [sum(Ti[i, j] * zk[i] for i in range(n)) for j in range(n)]
    diff = pari.idealhnf(nf, pari.nfinit(K.pol)[4][4]) if False else None
    rec = res.record()["orthants"][0]
    fac = []
    for Fc in rec["facets"]:
        if Fc["d"] != 1: continue
        dl = sum(int(c) * w for c, w in zip(Fc["c"], dual))
        for pt in Fc["lattice_points"]:
            x = sum(int(c) * b for c, b in zip(pt, zk))
            assert pari.trace(dl * x) == 1
        cp = pari.charpoly(dl)
        assert all((-1) ** (n - i) * cp[i] > 0 for i in range(n))      # delta >> 0
        # c = delta * different (integral ideal); different = (codifferent)^-1
        I = pari.idealmul(nf, pari.nfalgtobasis(nf, dl.lift()), pari.idealinv(nf, pari.idealhnf(nf, pari.matrix(n, n, [x for w in dual for x in pari.nfalgtobasis(nf, w.lift())]).mattranspose())))
        N = int(pari.idealnorm(nf, I)); assert pari.denominator(pari.idealnorm(nf, I)) == 1
        assert N == abs(pari.norm(dl)) * abs(int(K.field_disc)), (N,)
        rho = 0
        if N > 1:
            F = pari.idealfactor(nf, I)
            byp = {}
            for k in range(int(pari.matsize(F)[0])):
                P = F[k, 0]; v = int(F[k, 1])
                p = int(P[0]); e = int(P[2]); f = int(P[3])
                byp[p] = byp.get(p, 0) + f * min(v, e)
            rho = max(byp.values())
        fac.append(dict(npts=len(Fc["lattice_points"]), N=N, rho=rho))
    def ok(rk):
        return all(F["npts"] <= rk * (3 - F["rho"]) for F in fac)
    o = dict(label=r["label"], disc=r["disc"], mu1_old=r["mu1"], facets=fac,
             univ2_possible=ok(2), univ3_possible=ok(3),
             old2=r["mu1"] <= 6, old3=r["mu1"] <= 9)
    fo.write(json.dumps(o) + "\n"); fo.flush()
