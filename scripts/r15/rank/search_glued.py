"""EXPLORATION: X in Sym_3(Z), char poly (x^2 - a x - 1)(x - e), NOT block-split over Z (glued),
|entries| <= B.  Evaluate M0(X) = O^3, Gram al_E I + mu_E X.  Usage: search_glued.py D a B out"""
import sys, json, time, itertools
from fieldrun import *
D, a, B, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
R = run_edge(D); al, mu = R['al'], R['mu']; deltas = edge_deltas(D); q = lambda k: QF(D, k, 0)
def cp(X):
    (x11,x12,x13),(_,x22,x23),(_,_,x33) = X
    c2 = x11+x22+x33; c1 = x11*x22+x11*x33+x22*x33-x12**2-x13**2-x23**2
    c0 = x11*x22*x33+2*x12*x13*x23-x11*x23**2-x22*x13**2-x33*x12**2
    return c2, c1, c0
seen = set(); f = open(out, 'w'); n = 0
for e in range(0, a + 1):
    # (x^2-ax-1)(x-e) = x^3 -(a+e)x^2 + (ae-1)x + e
    tgt = (a + e, a * e - 1, -e)
    for d in itertools.product(range(-1, a + 2), repeat=3):
        if sum(d) != a + e or not (d[0] <= d[1] <= d[2]): continue
        for o in itertools.product(range(-B, B + 1), repeat=3):
            X = ((d[0], o[0], o[1]), (o[0], d[1], o[2]), (o[1], o[2], d[2]))
            if cp(X) != tgt: continue
            split = any(X[i][j] == 0 and X[i][k] == 0 for i, j, k in ((0,1,2),(1,0,2),(2,0,1)))
            G = [[(al if i == j else q(0)) + q(X[i][j]) * mu for j in range(3)] for i in range(3)]
            try: dt = check_classical_tp(G)
            except AssertionError: continue
            key = (tuple(sorted(d)), tuple(sorted(abs(x) for x in o)), e, split)
            cl, per = classes(D, G, deltas=deltas); n += 1
            rec = dict(X=X, e=e, split=split, Ndet=str(dt.norm()), classes=len(cl), per=[len(v) for v in per])
            f.write(json.dumps(rec) + '\n'); f.flush()
print('evaluated', n)
