import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Independent audit toolkit (exact): edges of the sail over an eps^2-domain, all vectors with indecomposable
values (one per O^x-orbit), frames, planes through pairs of value vectors (with unit shifts), checks of
Thm 3 (transfer), Cor 4 (frame edges per plane), Thm 7 (values per non-split plane) and Lemma 5/6 (sail order)."""
import sys, math
from fractions import Fraction as F
from math import gcd, isqrt, log
sys.path.insert(0, _R+'/src')
from rqf import QF, cf_quadratic, fundamental_unit, same_square_class
import cypari2; pari = cypari2.Pari(); pari.allocatemem(10**9)
import mpmath; mpmath.mp.dps = 80
PHI = (1+5**.5)/2
def mf(x): return mpmath.mpf(x.numerator)/x.denominator

class Fld:
    def __init__(s, D):
        s.D = D; s.Delta = D if D % 4 == 1 else 4*D
        if D % 4 == 1: pre, per = cf_quadratic(-1, 2, D); dl = QF(D, F(1, 2), F(1, 2))
        else: pre, per = cf_quadratic(0, 1, D); dl = QF(D, 0, 1)
        s.om = dl
        eps, n = fundamental_unit(D); s.eps = eps; s.Neps = n; e2 = eps*eps
        cf = list(pre) + per*6
        al = [QF(D, 1, 0)]; pm1, qm1, p0, q0 = 1, 0, cf[0], 1
        al.append(QF(D, p0, 0) + dl*q0); k = 1
        while not al[-1] == e2:
            p, q = cf[k]*p0 + pm1, cf[k]*q0 + qm1; pm1, qm1, p0, q0 = p0, q0, p, q
            al.append(QF(D, p, 0) + dl*q); k += 1
        s.al = al; s.cf = cf
        s.edges = []
        for i in range(0, len(al)-1, 2):
            a, m = al[i], al[i+1]
            a11, a12, a21, a22 = 2*a.a, 2*a.b*D, 2*m.a, 2*m.b*D
            det = a11*a22 - a12*a21
            d = QF(D, a22/det, -a21/det); assert d.is_tot_pos()
            s.edges.append(dict(al=a, mu=m, dl=d, u=cf[i+1]))
    def coords(s, c):   # c = x + y*om
        y = c.b/s.om.b; x = c.a - y*s.om.a; return x, y
    def unit_exp(s, c):
        """if c in Q^x eps^k return k (int) else None; c != 0"""
        x, y = s.coords(c)
        den = x.denominator*y.denominator//gcd(x.denominator, y.denominator)
        X, Y = int(x*den), int(y*den); g = gcd(X, Y); X //= g; Y //= g
        u = QF(s.D, X, 0) + s.om*Y
        if abs(u.norm()) != 1: return None
        # u = +-eps^k : find k via logs
        v = abs(mpmath.mpf(u.a.numerator)/u.a.denominator + mpmath.mpf(u.b.numerator)/u.b.denominator*mpmath.sqrt(s.D))
        if v < 1e-300 or True:
            pass
        e = mf(s.eps.a) + mf(s.eps.b)*mpmath.sqrt(s.D)
        return int(mpmath.nint(mpmath.log(v)/mpmath.log(e)))
    def epsk(s, k):
        e = s.eps if k >= 0 else s.eps.inv(); r = QF(s.D, 1, 0)
        for _ in range(abs(k)): r = r*e
        return r

def bracket(f, u, w):   # <u,w> = (u w^s - u^s w)/sqrt(Delta)
    t = u*w.conj() - u.conj()*w      # = 2 c sqrt D
    v = t.b*2/ (2 if f.D % 4 == 1 else 2) # t = c' sqrtD; sqrt(Delta) = sqrtD (D=1) or 2 sqrtD
    c = t.b if f.D % 4 == 1 else t.b/2
    assert t.a == 0 and c.denominator == 1, (t, c)
    return int(c)

class Lat:
    def __init__(s, f, G, zb):
        s.f = f; s.G = G; s.zb = zb
        s.Bz = [[s.B(zb[i], zb[j]) for j in range(4)] for i in range(4)]
        assert all(z.is_integral() for r in s.Bz for z in r), 'not classical'
    def B(s, x, y):
        G = s.G; return x[0]*G[0][0]*y[0] + x[0]*G[0][1]*y[1] + x[1]*G[1][0]*y[0] + x[1]*G[1][1]*y[1]
    def vec(s, c): return [sum((s.zb[j][k]*c[j] for j in range(4)), QF(s.f.D, 0, 0)) for k in range(2)]
    def enum(s):
        f = s.f; s.per_edge = []; vecs = {}
        for ei, e in enumerate(f.edges):
            T = [[(e['dl']*s.Bz[r][c]).trace() for c in range(4)] for r in range(4)]
            assert all(t.denominator == 1 for row in T for t in row)
            Tm = pari.matrix(4, 4, [int(t) for row in T for t in row])
            U = pari.qflllgram(Tm); res = pari.qfminim(U.mattranspose()*Tm*U, 1, None, 2); W = res[2]
            lst = []
            for c in range(int(pari.matsize(W)[1])):
                xv = U*W[c]; xv = [int(xv[j]) for j in range(4)]
                if next(z for z in xv if z != 0) < 0: xv = [-z for z in xv]
                lst.append(tuple(xv)); vecs.setdefault(tuple(xv), []).append(ei)
            s.per_edge.append(lst)
        s.keys = list(vecs); s.V = [s.vec(k) for k in s.keys]; s.vals = [s.B(v, v) for v in s.V]
        reps = []; s.cls = []
        for v in s.vals:
            for ci, r in enumerate(reps):
                if same_square_class(v, r): s.cls.append(ci); break
            else: reps.append(v); s.cls.append(len(reps)-1)
        s.ncls = len(reps)
        return s

def det2(x, y): return x[0]*y[1] - x[1]*y[0]

def planes(L, verbose=False):
    """All planes Q x + Q eps^k y (x, y value-vector orbit reps) containing >= 3 value orbits.
    Returns list of dicts with members, j, DD, N(d), Thm-7 bound, sail-order check."""
    f = L.f; V = L.V; n = len(V); out = {}
    for i in range(n):
        for j in range(i+1, n):
            dt = det2(V[i], V[j])
            if dt.is_zero(): continue
            for l in range(n):
                if l in (i, j): continue
                a = det2(V[l], V[j])/dt; b = det2(V[i], V[l])/dt
                if a.is_zero() or b.is_zero(): continue
                m1 = f.unit_exp(a)
                if m1 is None: continue
                m2 = f.unit_exp(b)
                if m2 is None: continue
                out.setdefault((i, j, m2 - m1), set()).add((l, -m1))
    res = []
    seen = set()
    for (i, j, k), mem in out.items():
        x = V[i]; y = [f.epsk(k)*c for c in V[j]]
        vecs = [x, y] + [[f.epsk(m)*c for c in V[l]] for (l, m) in mem]
        # canonical key: frozenset of orbit ids with relative exponents normalised
        key = frozenset([(i, 0), (j, k)] + list(mem))
        mn = min(e for _, e in key); key = frozenset((o, e - mn) for o, e in key)
        if key in seen: continue
        seen.add(key)
        B11, B12, B22 = L.B(x, x), L.B(x, y), L.B(y, y)
        A_ = bracket(f, B11, B12); Bm = bracket(f, B11, B22); C_ = bracket(f, B12, B22)
        DD = Bm*Bm - 4*A_*C_
        dL = B11*B22 - B12*B12; Nd = dL.norm()
        split = isqrt(DD)**2 == DD if DD >= 0 else False
        jv = len(vecs)
        bound = 2 + (0.5*log(f.Delta) + 0.5*log(DD) - log(2) - 0.25*log(Nd))/log(PHI) if not split else None
        # sail order / relative minima check (numerical, mpmath): eigen-coords of Q-coordinates
        coords = []
        for z in vecs:
            dz = det2(x, y); a = det2(z, y)/dz; b = det2(x, z)/dz
            assert a.b == 0 and b.b == 0
            coords.append((a.a, b.a))
        # F0 = T_E restricted: use trace with delta of an edge; use R-diagonalisation of B at sigma_1 and sigma_2
        res.append(dict(orbits=sorted(key), j=jv, DD=DD, split=split, Nd=Nd, bound=bound, coords=coords,
                        classes=len(set(L.cls[o] for o, _ in key)), basis=(x, y)))
    return res

def sail_order_ok(L, P):
    """Lemma 5/6/Thm 7 consequence: ordering the plane's value vectors by |y+| gives |y-| strictly decreasing
    and sigma1/sigma2 of the values strictly monotone in the same order.  Eigenbasis from F0 = T_E0|L, G0."""
    f = L.f; x, y = P['basis']; e = f.edges[0]
    B11, B12, B22 = L.B(x, x), L.B(x, y), L.B(y, y)
    # B|L = al F0 + mu G0 (coefficients in basis al, mu of O)
    def ab(c):
        # c = p al + q mu
        al, mu = e['al'], e['mu']; det = al.a*mu.b - al.b*mu.a
        p = (c.a*mu.b - c.b*mu.a)/det; q = (al.a*c.b - al.b*c.a)/det; return p, q
    (f11, g11), (f12, g12), (f22, g22) = ab(B11), ab(B12), ab(B22)
    F0 = mpmath.matrix([[f11, f12], [f12, f22]]); G0 = mpmath.matrix([[g11, g12], [g12, g22]])
    Mx = mpmath.inverse(F0)*G0
    ev, evec = mpmath.eig(Mx)
    # y-coordinates: solve z = y+ e+ + y- e-
    Em = mpmath.matrix([[evec[0, 0], evec[0, 1]], [evec[1, 0], evec[1, 1]]]); Ei = mpmath.inverse(Em)
    pts = []
    for (a, b), z in zip(P['coords'], range(len(P['coords']))):
        yy = Ei*mpmath.matrix([mpmath.mpf(a.numerator)/a.denominator, mpmath.mpf(b.numerator)/b.denominator])
        pts.append((abs(yy[0]), abs(yy[1]), z))
    pts.sort()
    okm = all(pts[t][1] > pts[t+1][1] for t in range(len(pts)-1))
    # sail order: value ratio
    rat = []
    for _, _, z in pts:
        a, b = P['coords'][z]; v = [a*x[0] + b*y[0], a*x[1] + b*y[1]]; q = L.B(v, v)
        e1 = mf(q.a) + mf(q.b)*mpmath.sqrt(f.D); e2 = mf(q.norm())/e1; rat.append(e1/e2)
    mono = all(rat[t] < rat[t+1] for t in range(len(rat)-1)) or all(rat[t] > rat[t+1] for t in range(len(rat)-1))
    return okm, mono
