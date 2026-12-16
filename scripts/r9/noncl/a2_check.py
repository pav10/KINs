"""Theorem N2 check: on every edge with an integer c, c - y_- > 2/sqrt3, y_+ - c > 2/sqrt3, the free
lattice with Gram [[nu+(c-1)mu, -(nu+c mu)/2], [., nu+(c+1)mu]] is Q-integral, totally positive
and has roots on E with the 3 values c-1, c, c+1 (exact evaluation)."""
import sys, math; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); sys.path.insert(0,__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from fractions import Fraction as F
from rqf import QF
from edge_nc import edges, delta_of
from lattice import enum_short_reduced, vec_value, Bform
nE = nOK = 0
for D in range(2, int(sys.argv[1])):
    if any(D % (p * p) == 0 for p in range(2, 40)) or math.isqrt(D) ** 2 == D: continue
    es, s = edges(D)
    for nu, mu, u in es:
        dl = delta_of(nu, mu)
        e1, e2 = nu.emb(), mu.emb()
        n1, n2 = float(nu.norm()), float(mu.norm())
        ys = sorted([-e1[0] / e2[0], -(n1 / e1[0]) / (n2 / e2[0])])
        ym, yp = ys
        cs = [c for c in range(0, u + 1) if c - ym > 2 / 3 ** .5 + 1e-9 and yp - c > 2 / 3 ** .5 + 1e-9]
        if not cs: continue
        c = cs[0]
        a, b2, g = nu + mu * (c - 1), -(nu + mu * c), nu + mu * (c + 1)
        b = b2 * F(1, 2)
        G = [[a, b], [b, g]]
        det = a * g - b * b
        assert det.is_tot_pos()
        one, z, w = QF(D, 1), QF(D, 0), (QF(D, F(1,2), F(1,2)) if D % 4 == 1 else QF(D, 0, 1))
        basis = [(one, z), (w, z), (z, one), (z, w)]
        G2 = [[x * 2 for x in r] for r in G]
        T2 = [[int((dl * Bform(G2, basis[i], basis[j])).trace()) for j in range(4)] for i in range(4)]
        vals = {vec_value(D, G, basis, v) for _, v in enum_short_reduced(T2, 2)}
        want = {nu + mu * k for k in (c - 1, c, c + 1)}
        nE += 1
        if want <= vals: nOK += 1
        else: print('FAIL', D, u, c)
print('edges tested', nE, 'ok', nOK)
