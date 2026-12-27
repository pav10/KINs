import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json
sys.path.insert(0,_R+'/scripts/r15/thomas')
import domx
from domx import pari
from collections import defaultdict
from cap import rest_pairs
for a in map(int, sys.argv[1:]):
    Fa = domx.Fld(a)
    K = Fa.topari
    R = rest_pairs(a)
    byd = defaultdict(list)
    for r in R: byd[tuple(r[0])].append(r)
    npath = 0; stats = defaultdict(int)
    for d, L in byd.items():
        de = K(d)
        adj = defaultdict(list)
        for r in L:
            x = (tuple(r[1]), tuple(r[2]), tuple(r[3])); y = (tuple(r[4]), tuple(r[5]), tuple(r[6]))
            adj[x].append((y, K(r[7]))); 
        for x in adj:
            al = K(x[0]); bx = K(x[2]); Dx = al*de - bx**2
            nb = adj[x]
            for i in range(len(nb)):
                for j in range(i+1, len(nb)):
                    (y, gy), (z, gz) = nb[i], nb[j]
                    if y[0] == z[0] or y[0]==z[1] or y[1]==z[0] or y[1]==z[1]: stats['valclash']+=1; continue
                    by = K(y[2]); bz = K(z[2])
                    ly = gy*de - bx*by; lz = gz*de - bx*bz
                    if Dx == 0: stats['Dx0'] += 1; continue
                    lyz = ly*lz/Dx
                    gyz = (by*bz + lyz)/de
                    co = Fa.frompari(gyz) if pari.denominator(pari.lift(gyz)) == 1 and all(pari.denominator(c)==1 for c in pari.Vec(pari.lift(gyz))) else None
                    if co is None:
                        stats['nonint'] += 1; print(a, d, 'nonint', x[:2], y[:2], z[:2])
                    else:
                        stats['c=%d' % co[0]] += 1; print(a, d, 'c', co, x[:2], y[:2], z[:2])
    print('a', a, dict(stats))
