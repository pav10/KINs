#!/usr/bin/env python3
"""Per-edge value counts vs Q_E = |N(mu_E)| over ALL maximal integral overlattices of all
R1 frames.  Usage: edgeQ.py out.jsonl D1 D2 ..."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src"))
from complete import (FieldData, frames, DiscModule, overlattice_basis, edge_values, class_count)
from lattice import edge_deltas
from fractions import Fraction as F
out = sys.argv[1]
for D in map(int, sys.argv[2:]):
    fd = FieldData(D); ar = fd.ar
    Delta = D if D % 4 == 1 else 4 * D
    dl = edge_deltas(D)
    Qs = [abs(d.norm()) * Delta for d in dl]
    assert all(q.denominator == 1 for q in Qs)
    Qs = [int(q) for q in Qs]
    viol = []; lat = []
    for key, al, be, b in frames(fd):
        A = DiscModule(ar, ar.from_qf(al), ar.from_qf(b), ar.from_qf(be))
        G = [[al, b], [b, be]]
        for _, gens, m in A.isotropic_submodules():
            if not m: continue
            ev = edge_values(fd, G, overlattice_basis(fd, G, gens))
            cnt = [len(e) for e in ev]
            ssq = class_count([v for e in ev for v in e])
            for q, c in zip(Qs, cnt):
                if c >= 3 and q != 1: viol.append((q, c))
            lat.append((ssq, cnt))
    rec = dict(D=D, s=len(dl), Q=Qs, n=len(lat), viol=viol,
               maxS=max([x[0] for x in lat], default=0),
               lat_top=sorted(lat, key=lambda x: -x[0])[:5],
               all=lat)
    with open(out, "a") as f: f.write(json.dumps(rec) + "\n")
    print(D, "s", len(dl), "Q", Qs, "n", len(lat), "viol", viol, "S", rec["maxS"], flush=True)
