"""EXPLORATION (EMPIRICAL): ternary lattices M0(X) = O^3 with Gram al_E I + mu_E X, X in Sym_3(Z)
(a 3-frame on the run edge E), all X with diag in [0,a], |offdiag| <= B up to signed permutations.
Outcome: max s_sq over the family vs the binary frame value s (non-unimodular) and s+1 (binary + <gamma>).
Usage: search3frame.py D a B out.jsonl"""
import sys, json, time, itertools
from fieldrun import *
D, a, B, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
R = run_edge(D); al, mu = R['al'], R['mu']
assert R['a'] == a, R
deltas = edge_deltas(D)
q = lambda k: QF(D, k, 0)
perms = []
for p in itertools.permutations(range(3)):
    for sg in itertools.product((1, -1), repeat=3):
        perms.append((p, sg))
def canon(X):
    best = None
    for p, sg in perms:
        Y = tuple(tuple(sg[i] * sg[j] * X[p[i]][p[j]] for j in range(3)) for i in range(3))
        if best is None or Y < best: best = Y
    return best
seen = set(); best = 0; n = 0; t0 = time.time()
f = open(out, 'w')
for d in itertools.product(range(a + 1), repeat=3):
    if not (d[0] <= d[1] <= d[2]): continue
    for o in itertools.product(range(-B, B + 1), repeat=3):
        X = ((d[0], o[0], o[1]), (o[0], d[1], o[2]), (o[1], o[2], d[2]))
        c = canon(X)
        if c in seen: continue
        seen.add(c)
        G = [[(al if i == j else q(0)) + q(X[i][j]) * mu for j in range(3)] for i in range(3)]
        try: dt = check_classical_tp(G)
        except AssertionError: continue
        # skip decomposable X (block diagonal after perm) -- keep, but flag
        split = any(X[i][j] == 0 and X[i][k] == 0 for i, j, k in ((0,1,2),(1,0,2),(2,0,1)))
        cl, per = classes(D, G, deltas=deltas)
        n += 1
        rec = dict(X=X, split=split, Ndet=str(dt.norm()), classes=len(cl), per=[len(v) for v in per])
        f.write(json.dumps(rec) + '\n'); f.flush()
        if len(cl) >= best:
            best = len(cl); print(rec, flush=True)
print('evaluated', n, 'best', best, 'sec', round(time.time() - t0))
