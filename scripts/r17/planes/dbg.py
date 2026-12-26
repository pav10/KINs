import sys
exec(open('tglue.py').read().split('random.seed')[0])
D = int(sys.argv[1]); N = int(sys.argv[2]); k = int(sys.argv[3]); f = Fld(D)
l2 = QF(D, *map(F, sys.argv[4].split('/'))) if False else eval(sys.argv[4]); l1 = eval(sys.argv[5])
out = []; L = run(D, l1*N, l2*N, N, 1, k, out)
print('ncls', L.ncls, 'nvec', len(L.V))
for v, q in zip(L.V, L.vals): print(v, q, q.norm())
print(out)
