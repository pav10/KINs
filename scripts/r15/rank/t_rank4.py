"""Rank 4: M_{X1} ⊥ M_{X2} (two frame lattices, same run edge, different interior pairs), and rank 3: M_{X} ⊥ <1>.
Usage: t_rank4.py D a i1 m1 i2 m2"""
import sys, time, json
from fieldrun import *
D, a, i1, m1, i2, m2 = map(int, sys.argv[1:7])
R = run_edge(D); al, mu = R['al'], R['mu']
G1 = frameG(D, al, mu, a, i1, m1); G2 = frameG(D, al, mu, a, i2, m2)
out = dict(D=D, s=R['s'], run=(R['r'], R['a']))
for name, G in [('X1', G1), ('X2', G2), ('X1+X2', diag_sum(G1, G2)), ('X1+<1>', diag_sum(G1, [[QF(D,1,0)]]))]:
    dt = check_classical_tp(G); t = time.time()
    cl, per = classes(D, G)
    out[name] = dict(Ndet=str(dt.norm()), classes=len(cl), per=[len(v) for v in per], sec=round(time.time()-t,1))
print(json.dumps(out))
