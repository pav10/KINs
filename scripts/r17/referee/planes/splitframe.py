import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# Split frame planes: G = alpha I + mu X on an edge, X integral with square disc, non-diagonal.
# Plane L = Z v1 + Z v2 of the free lattice O v1 + O v2.  Enumerate ALL value vectors of L (all edges), count orbits/classes.
import sys, math, itertools
sys.path.insert(0, _R+'/scripts/r16/referee/planes')
from aud import Fld
from split import K, values, nclasses, sqf
from rqf import QF
lo, hi, R = map(int, sys.argv[1:4]); hist = {}; ex = None
for D in range(lo, hi+1):
    if math.isqrt(D)**2 == D or not sqf(D): continue
    f = Fld(D); k = K(D)
    for e in f.edges:
        al, mu = e['al'], e['mu']
        for x11, x12, x22 in itertools.product(range(-1, R+1), range(1, R+1), range(-1, R+1)):
            dd = (x11-x22)**2 + 4*x12*x12
            if math.isqrt(dd)**2 != dd: continue
            G = [[al + mu*x11, mu*x12], [mu*x12, al + mu*x22]]
            dt = G[0][0]*G[1][1] - G[0][1]*G[0][1]
            if not (G[0][0].is_tot_pos() and dt.is_tot_pos()): continue
            vs = values(k, G)
            if vs is None: continue
            key = (len(vs), nclasses(vs)); hist[key] = hist.get(key, 0) + 1
            if key[1] >= 2 and ex is None: ex = (D, str(al), str(mu), (x11, x12, x22), [v for v, _ in vs], [str(q) for _, q in vs])
            if key[0] >= 3: print('>=3 orbits', D, (x11, x12, x22), vs, flush=True)
print('hist (orbits, classes)', hist); print('example', ex)
