import os as _os
"""Rank-r exact enumerator of square classes of indecomposables represented by a classical
totally positive definite O-lattice over K = Q(sqrt D) (pure Python, exact).
Method (per-face lemma, Thm 15.1): an indecomposable on edge E is Q(v) with T_E(v) = Tr(delta_E Q(v)) = 1,
and conversely T_E(v) = 1 forces Q(v) to lie on E (indecomposable).  For each edge rep mod (O^x)^2
we LLL-reduce the integral rank-(2r) Gram T_E exactly and Fincke-Pohst for norm 1 (exact acceptance).
Repo code used read-only: rqf.QF, rqf.same_square_class, lattice.edge_deltas/lll_gram/enum_short."""
import sys, os
KINS = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")
for p in ("src", "scripts/r11/edges", "scripts/r13/runs", "scripts/r14/frames"):
    sys.path.insert(0, os.path.join(KINS, p))
from fractions import Fraction as F
from rqf import QF, same_square_class
from lattice import edge_deltas, lll_gram, enum_short

def omega(D):
    return QF(D, F(1, 2), F(1, 2)) if D % 4 == 1 else QF(D, 0, 1)

def bform(G, v, w):
    r = len(G); D = G[0][0].D
    s = QF(D, 0, 0)
    for a in range(r):
        if v[a].is_zero(): continue
        for b in range(r):
            if w[b].is_zero(): continue
            s = s + v[a] * G[a][b] * w[b]
    return s

def free_basis(D, r):
    one, z, w = QF(D, 1, 0), QF(D, 0, 0), omega(D)
    B = []
    for c in (one, w):
        for k in range(r):
            B.append(tuple(c if j == k else z for j in range(r)))
    return B

def check_classical_tp(G):
    r = len(G)
    for a in range(r):
        for b in range(r):
            assert G[a][b] == G[b][a] and G[a][b].is_integral()
    # leading principal minors totally positive
    import itertools
    def det(M):
        n = len(M)
        if n == 1: return M[0][0]
        s = QF(M[0][0].D, 0, 0)
        for j in range(n):
            minor = [row[:j] + row[j+1:] for row in M[1:]]
            t = M[0][j] * det(minor)
            s = s + t if j % 2 == 0 else s - t
        return s
    for k in range(1, r + 1):
        assert det([row[:k] for row in G[:k]]).is_tot_pos(), "not totally positive definite"
    return det(G)

def classes(D, G, basis=None, deltas=None, want_values=False):
    """returns (class reps, per-edge list of distinct values) ; exact & complete."""
    r = len(G)
    if basis is None: basis = free_basis(D, r)
    n = len(basis); assert n == 2 * r
    if deltas is None: deltas = edge_deltas(D)
    Bm = [[bform(G, basis[a], basis[b]) for b in range(n)] for a in range(n)]
    cls, per = [], []
    for dl in deltas:
        T = [[(dl * Bm[a][b]).trace() for b in range(n)] for a in range(n)]
        assert all(t.denominator == 1 for row in T for t in row), "T_E not integral (lattice not classical?)"
        T = [[int(t) for t in row] for row in T]
        Tr, U = lll_gram(T)
        vals = []
        for nv, wv in enum_short(Tr, 1):
            if nv != 1: continue
            v = [sum(wv[i] * U[i][j] for i in range(n)) for j in range(n)]
            x = QF(D, 0, 0)
            vec = [QF(D, 0, 0)] * r
            for a in range(n):
                if v[a]:
                    vec = [vec[k] + basis[a][k] * v[a] for k in range(r)]
            val = bform(G, vec, vec)
            assert (dl * val).trace() == 1 and val.is_tot_pos()
            if val not in vals: vals.append(val)
            if not any(same_square_class(val, c) for c in cls): cls.append(val)
        per.append(vals)
    return cls, per

def diag_sum(*Gs):
    D = Gs[0][0][0].D; r = sum(len(g) for g in Gs)
    out = [[QF(D, 0, 0)] * r for _ in range(r)]
    o = 0
    for g in Gs:
        k = len(g)
        for a in range(k):
            for b in range(k): out[o + a][o + b] = g[a][b]
        o += k
    return out
