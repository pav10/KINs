import sys, random
exec(open('tglue.py').read().split('random.seed')[0])
stats = {}; viol = 0; cnt = 0
Ds = [int(x) for x in sys.argv[1].split(',')]
for D in Ds:
  f = Fld(D)
  for N in [5, 10, 13, 17, 25, 26, 29]:
    ks = [k for k in range(1, N) if (k*k + 1) % N == 0]
    for k in ks[:1]:
      for lb in [QF(D, 1, 0), f.om, f.edges[0]['mu'] if f.edges[0]['mu'].is_tot_pos() else QF(D, 2, 0)]:
        for na in range(-4, 5):
          for nb in range(-2, 3):
            nu = QF(D, na, 0) + f.om*nb
            l2 = lb; l1 = lb + nu*N
            if not (l1.is_tot_pos() and l2.is_tot_pos()): continue
            out = []; L = run(D, l1*N, l2*N, N, 1, k, out)
            if L is None: continue
            cnt += 1
            for r in out:
                if r[0] == 'DD0': continue
                stats[r[7]] = stats.get(r[7], 0) + 1
                if not r[-1]: viol += 1; print('VIOL', r, flush=True)
                elif r[7] >= 4: print(r, flush=True)
print('lattices', cnt, 'split planes (>=3 value orbits) by #values', stats, 'violations', viol)
