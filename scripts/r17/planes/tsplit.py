import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# Test of Theorem S (split planes): every split rational plane with >=3 value orbits satisfies
# j <= 4 + log(sqrt(Delta*DD)/(2 N(d)^{1/4}))/log(phi)  (DD>0); DD=0 never has >= 2 values.
import sys, itertools
sys.path.insert(0, _R+'/scripts/r16/referee/planes')
from aud import *
def freebasis(f): z = QF(f.D, 0, 0); o = QF(f.D, 1, 0); return [[o, z], [f.om, z], [z, o], [z, f.om]]
def sqfree(n): return all(n % (p*p) for p in range(2, isqrt(n)+1))
lo, hi, R = map(int, sys.argv[1:4]); nsp = 0; worst = -99; viol = 0; dd0 = 0
for D in range(lo, hi+1):
    if isqrt(D)**2 == D or not sqfree(D): continue
    f = Fld(D); q = lambda k: QF(D, k, 0)
    for ei, e in enumerate(f.edges):
        al, mu = e['al'], e['mu']
        for x11, x12, x22 in itertools.product(range(-R, R+1), range(0, R+1), range(-R, R+1)):
            if x11 > x22: continue
            G = [[al + q(x11)*mu, q(x12)*mu], [q(x12)*mu, al + q(x22)*mu]]
            dt = G[0][0]*G[1][1] - G[0][1]*G[0][1]
            if not (G[0][0].is_tot_pos() and G[1][1].is_tot_pos() and dt.is_tot_pos()): continue
            L = Lat(f, G, freebasis(f)).enum()
            for P in planes(L):
                if not P['split']: continue
                nsp += 1
                if P['DD'] == 0: dd0 += 1; print('DD=0 plane with', P['j'], D, flush=True); continue
                b = 4 + (0.5*log(f.Delta) + 0.5*log(P['DD']) - log(2) - 0.25*log(P['Nd']))/log(PHI)
                worst = max(worst, P['j'] - b)
                if P['j'] > max(4, b): viol += 1; print('VIOL', D, ei, (x11, x12, x22), P['j'], b, flush=True)
print('split planes', nsp, 'DD=0', dd0, 'violations', viol, 'max j - bound', worst)
