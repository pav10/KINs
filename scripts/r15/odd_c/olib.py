import os as _os
"""Odd-period frame lattices: helpers (own code; uses repo QF, exact_sq_classes, edgemodel.field)."""
import os, sys
ROOT = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")
for p in ("scripts/r11/edges", "scripts/r13/runs", "scripts/r14/frames", "src"):
    sys.path.insert(0, os.path.join(ROOT, p))
from fractions import Fraction as F
from rqf import QF, same_square_class
from lib import matP, yfield, betas, basisK, sqfree
from lattice import exact_sq_classes

def tvals_any(P):
    h, g, g2, h2 = matP(P); assert g == g2
    t0 = (-h2*pow(g, -1, h)) % h if h > 1 else 0
    return h, g, h2, t0

def sail(P, t):
    D, y, n0 = yfield(P, t)
    n = len(P)
    B = betas(P, t, y, 4*n + 10)
    beta = lambda i: B[i+1]
    return D, y, n0, beta

def frame_gram(beta, j, X):
    """Gram alpha_j I + mu_j X (alpha_j = beta_{2j-1}, mu_j = beta_{2j})."""
    al, mu = beta(2*j-1), beta(2*j)
    D = al.D; q = lambda k: QF(D, k, 0)
    return [[al + q(X[0][0])*mu, q(X[0][1])*mu], [q(X[1][0])*mu, al + q(X[1][1])*mu]]

def det2(G): return G[0][0]*G[1][1] - G[0][1]*G[1][0]

def classes(D, G):
    return exact_sq_classes(D, G, basisK(D))
