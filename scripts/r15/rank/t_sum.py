"""Orthogonal sums of frame lattices and their eps-twists (Theorem B of proofs.txt).
Usage: t_sum.py D a  i1,m1[,e]  i2,m2[,e] ...   (',e' = scale the block by eps)"""
import sys, time, json
from fieldrun import *
from rqf import fundamental_unit
D, a = int(sys.argv[1]), int(sys.argv[2])
R = run_edge(D); al, mu = R['al'], R['mu']
e0, _ = fundamental_unit(D); eps = e0 if e0.is_tot_pos() else e0 * e0
blocks = []
for spec in sys.argv[3:]:
    parts = spec.split(','); i, m = int(parts[0]), int(parts[1])
    G = frameG(D, al, mu, a, i, m)
    if len(parts) > 2: G = [[eps * x for x in row] for row in G]
    blocks.append(G)
G = diag_sum(*blocks); dt = check_classical_tp(G); t = time.time()
cl, per = classes(D, G)
print(json.dumps(dict(D=D, s=R['s'], run=[R['r'], R['a']], blocks=sys.argv[3:], rank=len(G), Ndet=str(dt.norm()),
                      classes=len(cl), per=[len(v) for v in per], sec=round(time.time() - t, 1))))
