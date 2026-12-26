import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Test lemmas of proofs.txt on cubic sails (sails package, read-only).
For each field: V,E,F mod U+ (Euler V-E+F=0), all vertices N(v) <= sqrt(d), vertices are box-minima
(checked indirectly via norm), V vs R, V vs ideal-count bound, N2-bound ingredients.
usage: python3 vtest.py start count"""
import sys, json, math, os
sys.path.insert(0, _os.environ.get('SAILS_PATH', _os.path.join(_R, '..', 'sails')))
from sails.compute import compute_field
from fractions import Fraction
import cypari2
pari = cypari2.Pari()
start, cnt = int(sys.argv[1]), int(sys.argv[2])
rows = [json.loads(l) for l in open((_R + '/data/r7_cubic_fields.jsonl'))][start:start+cnt]
for r in rows:
    res = compute_field(r["coeffs"], tp_only=True)
    rec = res.record(); K = res.K
    o = rec["orthants"][0]
    d = rec["disc"]; R = float(rec["regulator"])
    O = res.orthants[0]
    # vertices mod U+: canonical points
    verts = set(); edges = set()
    for F in O.facets.values():
        vs = [O.canon_point(v)[0] for v in F.vertices]
        for v in vs: verts.add(tuple(v))
    nf = pari.nfinit(pari(f"Pol({list(reversed(r['coeffs']))})")) if False else None
    # norms of vertices via K
    norms = []
    for F in O.facets.values():
        for v in F.vertices:
            norms.append(abs(K.norm(v)) if hasattr(K, "norm") else None)
    V = len(verts); Fn = len(O.facets)
    # edges = ridges: sum over facets of #ridges / 2
    E2 = sum(len(F.ridges) for F in O.facets.values())
    E = Fraction(E2, 2)
    maxN = max(n for n in norms if n is not None) if norms and norms[0] is not None else None
    print(json.dumps(dict(disc=d, h=rec["class_number"], R=round(R, 4), V=V, E=float(E), F=Fn,
          euler=float(V - E + Fn), maxNv=float(maxN) if maxN is not None else None,
          sqrtd=round(math.sqrt(d), 2), V_over_R=round(V / R, 3), iota=o["num_indecomposables"])), flush=True)
