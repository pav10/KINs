import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, os
from fractions import Fraction as F
R = _R+''
for p in ('scripts/r11/edges', 'scripts/r13/runs', 'src'): sys.path.insert(0, os.path.join(R, p))
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from edgemodel import field
from flist import cf_period
from runs import runs
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from rqf import QF
import aud
D, a, i, mx, m = map(int, sys.argv[1:6])
cf = cf_period(D); s = len(cf); r, aa, bb, st = runs(cf); fld = field(D)
e = fld['edges'][st]; al, mu = e['al'], e['mu']; q = lambda k: QF(D, k, 0); th = fld['th']
G = [[al + q(i)*mu, q(mx)*mu], [q(mx)*mu, al + q(a-i)*mu]]
def co(g): c1 = g.b/th.b; c0 = g.a - c1*th.a; return [c0, c1]
def vec(v): return co(v[0]) + co(v[1])
z = q(0); one = q(1)
w = [-G[0][1], G[0][0]]; w2 = [G[1][1], -G[0][1]]
gens = [[one, z], [z, one], [th, z], [z, th]]
for ww in ([w, w2] if m > 1 else []):
    gens += [[ww[0]*F(1, m), ww[1]*F(1, m)], [th*ww[0]*F(1, m), th*ww[1]*F(1, m)]]
A = Matrix([vec(g) for g in gens]); den = 1
for x in A: den = den*x.q//__import__('math').gcd(den, x.q)
H = hermite_normal_form((A*den).applyfunc(int).T).T
rows = [list(H.row(k)) for k in range(H.rows) if any(H.row(k))]; assert len(rows) == 4
zb = [[q(F(rr[0], den)) + th*F(rr[1], den), q(F(rr[2], den)) + th*F(rr[3], den)] for rr in rows]
f = aud.Fld(D); L = aud.Lat(f, G, zb).enum()
Ps = aud.planes(L)
print('D', D, 's', s, 'vector orbits', len(L.V), 'classes', L.ncls)
for P in Ps:
    okm, mono = aud.sail_order_ok(L, P) if not P['split'] else (None, None)
    print(' plane: j', P['j'], 'classes', P['classes'], 'DD', P['DD'], 'split', P['split'], 'N(d)', P['Nd'], 'bound %.2f' % (P['bound'] or -1), 'order', okm, mono)
