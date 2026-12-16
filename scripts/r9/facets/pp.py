"""For each cubic field: every indecomposable of height>1 (parallelepiped point of a fine triangle),
its facet distance r_F, level L=Tr(delta'_F x), min trace m(x), and the minimiser's facet-level data."""
import sys, json, os, time
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..')); sys.path.insert(0, __import__('os').environ.get('SAILS_PATH', __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', '..', 'sails')))
import r7_cubic as R
from sails.sail import parallelepiped, pp_point
from sails.compute import compute_field
pari = R.pari
pari.allocatemem(2*10**9)
from fractions import Fraction as Fr

def run(coeffs, label):
    res = compute_field(coeffs, label=label, tp_only=True)
    K = res.K; O = R.Order(K.pol, K.zk); orth = res.orthants[0]
    facets = list(orth.facets.values())
    rmax = max(F.d for F in facets)
    pts = []; mons = []
    for F in facets:
        # check c primitive
        from math import gcd
        g = 0
        for t in F.c: g = gcd(g, int(t))
        for simplex in F.fine:
            M, Rr, ad = parallelepiped(simplex)
            for r in Rr:
                lev = int(sum(r))
                if lev == 0: continue
                x = pp_point(M, r, ad)
                L = sum(int(a)*int(b) for a, b in zip(F.c, x))
                m, dl = O.min_trace(O.elt(x))
                pts.append(dict(rF=F.d, ad=ad, L=L, m=m, gc=g))
        for w in F.lattice_points:
            m, _ = O.min_trace(O.elt(w))
            mons.append(dict(rF=F.d, m=m))
    t = max([p["m"] for p in pts] + [p["m"] for p in mons])
    return dict(label=label, coeffs=coeffs, rmax=rmax, nfac=len(facets), t=t,
                pts=pts, onsail_maxm=max(p["m"] for p in mons),
                onsail_viol=sum(p["m"] > p["rF"] for p in mons))

if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for line in open(__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'data', 'r7_cubic_fields.jsonl')):
        d = json.loads(line)
        if lo <= d["disc"] <= hi:
            r = run(d["coeffs"], d["label"]); r["t_data"] = d["t"]
            print(json.dumps(r), flush=True)
