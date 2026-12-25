import sys, time
from fieldrun import *
from lattice import exact_sq_classes
D, a, i, m = map(int, sys.argv[1:5])
R = run_edge(D); G = frameG(D, R['al'], R['mu'], a, i, m)
dt = check_classical_tp(G)
t = time.time(); cl, per = classes(D, G); t1 = time.time() - t
one, z, th = QF(D,1,0), QF(D,0,0), omega(D)
cl2, pe2 = exact_sq_classes(D, G, [(one,z),(z,one),(th,z),(z,th)])
print(dict(D=D, s=R['s'], run=(R['r'], R['a']), Ndet=dt.norm(), tern=len(cl), per=[len(v) for v in per], repo=len(cl2), repo_pe=pe2,
           same=all(any(same_square_class(x,y) for y in cl2) for x in cl) and len(cl)==len(cl2), sec=round(t1,1)))
