import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, time
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from aud import *
def freebasis(f): z = QF(f.D, 0, 0); o = QF(f.D, 1, 0); return [[o, z], [f.om, z], [z, o], [z, f.om]]
D = int(sys.argv[1]); f = Fld(D)
print('D', D, 'edges', len(f.edges), 'u', [e['u'] for e in f.edges][:40], 'Neps', f.Neps)
seenX = 0
for ei, e in enumerate(f.edges):
    al, mu = e['al'], e['mu']
    for X in ([[0, 1], [1, e['u']]],) + tuple(eval(a) for a in sys.argv[2:]):
        q = lambda k: QF(D, k, 0)
        G = [[al + q(X[0][0])*mu, q(X[0][1])*mu], [q(X[0][1])*mu, al + q(X[1][1])*mu]]
        dt = G[0][0]*G[1][1] - G[0][1]*G[0][1]
        if not (G[0][0].is_tot_pos() and dt.is_tot_pos()): continue
        t0 = time.time(); L = Lat(f, G, freebasis(f)).enum()
        Ps = planes(L)
        worst = 0; viol = []; ords = []
        for P in Ps:
            if P['split']: continue
            okm, mono = sail_order_ok(L, P); ords.append(okm and mono)
            worst = max(worst, P['j']/P['bound'])
            if P['j'] > P['bound']: viol.append(P['j'])
        mx = max([P['j'] for P in Ps], default=2); mxc = max([P['classes'] for P in Ps], default=2)
        print('edge', ei, 'u', e['u'], 'X', X, 'Ndet', dt.norm(), 'vec orbits', len(L.V), 'classes', L.ncls, 'planes>=3', len(Ps),
              'max j', mx, 'max classes/plane', mxc, 'split planes', sum(P['split'] for P in Ps), 'max j/bound %.2f' % worst,
              'viol', viol, 'order ok', all(ords), '%.1fs' % (time.time()-t0), flush=True)
