"""Per-facet data mod U+: r_F, |W_F|, A_F, #I_F (closed cone), rho(delta'_F diff) for r_F = 1."""
import sys, json
sys.path.insert(0, __import__('os').environ.get('SAILS_PATH', __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', '..', 'sails')))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9, silent=True)
from sails.compute import compute_field
n = 3
for line in sys.stdin:
    r = json.loads(line)
    res = compute_field(r["coeffs"], label=r["label"], tp_only=True)
    K = res.K; nf = pari.nfinit(K.pol)
    zk = [pari.Mod(b, K.pol) for b in K.zk]
    T = pari.matrix(n, n, [pari.trace(a * b) for a in zk for b in zk]); Ti = T ** -1
    dual = [sum(Ti[i, j] * zk[i] for i in range(n)) for j in range(n)]
    codiff = pari.idealhnf(nf, pari.matrix(n, n, [x for w in dual for x in pari.nfalgtobasis(nf, w.lift())]).mattranspose())
    diff = pari.idealinv(nf, codiff)
    rec = res.record()["orthants"][0]
    fac = []
    for Fc in rec["facets"]:
        dl = sum(int(c) * w for c, w in zip(Fc["c"], dual))
        I = pari.idealmul(nf, pari.nfalgtobasis(nf, dl.lift()), diff)
        N = int(pari.idealnorm(nf, I)); rho = 0
        if N > 1:
            F = pari.idealfactor(nf, I); byp = {}
            for k in range(int(pari.matsize(F)[0])):
                P = F[k, 0]; v = int(F[k, 1]); p = int(P[0]); e = int(P[2]); f = int(P[3])
                byp[p] = byp.get(p, 0) + f * min(v, e)
            rho = max(byp.values())
        W = len(Fc["lattice_points"]); A = Fc["volume"]; d = Fc["d"]
        fac.append(dict(r=d, W=W, A=A, I=W + (d - 1) * A, rho=rho, N=N, k=Fc["k"]))
    print(json.dumps(dict(label=r["label"], disc=r["disc"], iota=rec["num_indecomposables"], facets=fac)), flush=True)
