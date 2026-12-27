import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Independent Euler / edge-incidence / vertex-norm audit (sails read-only)."""
import sys, json, math, random
sys.path.insert(0, _os.environ.get('SAILS_PATH', _os.path.join(_R, '..', 'sails')))
from sails.compute import compute_field
from collections import Counter
rows = [json.loads(l) for l in open((_R + '/data/r7_cubic_fields.jsonl'))]
random.seed(int(sys.argv[1])); idx = sorted(random.sample(range(len(rows)), int(sys.argv[2])))
if len(sys.argv) > 3: idx = sorted(set(idx) | set(range(len(rows)-int(sys.argv[3]), len(rows))))
for i in idx:
    r = rows[i]
    res = compute_field(r["coeffs"], tp_only=True); K = res.K; O = res.orthants[0]
    d = res.record()["disc"]; R = float(res.record()["regulator"])
    verts = set(); inc = Counter(); minsides = 99; maxN = 0; onfac = Counter()
    for F in O.facets.values():
        minsides = min(minsides, len(F.vertices), len(F.ridges))
        for v in F.vertices:
            verts.add(O.canon_point(v)[0]); maxN = max(maxN, abs(K.norm(v)))
        vs = set(F.vertices)
        for Rg in F.ridges:
            ends = [F.W[j] for j in Rg.members if F.W[j] in vs]
            assert len(ends) == 2, ends
            s = tuple(a + b for a, b in zip(*ends))
            inc[O.canon_point(s)[0]] += 1
    V, E, Fn = len(verts), len(inc), len(O.facets)
    bad2 = sum(1 for c in inc.values() if c != 2)
    print(json.dumps(dict(i=i, d=d, V=V, E=E, F=Fn, euler=V-E+Fn, edge_inc_not2=bad2, minsides=minsides,
        F_le_2V=Fn <= 2*V, Nv_over_sqrtd=round(float(maxN)/math.sqrt(d), 3), V_over_R=round(V/R, 3))), flush=True)
