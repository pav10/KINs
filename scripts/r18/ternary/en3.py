import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Complete enumeration of maximal classical overlattices of free frame lattices F = (O^3, alpha I + mu Y)
on a sail edge E, and their square-class counts (tern.classes, exact).  Pure Python, exact."""
import sys, os, itertools
KINS = (_R + '')
for p in ("src", "scripts/r11/edges", "scripts/r15/rank"):
    sys.path.insert(0, os.path.join(KINS, p))
from fractions import Fraction as F
from math import gcd
from rqf import QF, same_square_class
from tern import classes, omega, check_classical_tp
from lattice import edge_deltas

def lcm(a, b): return a // gcd(a, b) * b

def coords(D, x):
    """x = c0 + c1*omega (rationals)"""
    w = omega(D)
    c1 = x.b / w.b
    c0 = x.a - c1 * w.a
    return (F(c0), F(c1))

def det3(M):
    D = M[0][0].D
    a = M
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1]) - a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            + a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))

def inv3(M):
    D = M[0][0].D; dt = det3(M)
    def cof(i, j):
        r = [k for k in range(3) if k != i]; c = [k for k in range(3) if k != j]
        m = M[r[0]][c[0]]*M[r[1]][c[1]] - M[r[0]][c[1]]*M[r[1]][c[0]]
        return m if (i+j) % 2 == 0 else -m
    return [[cof(j, i)/dt for j in range(3)] for i in range(3)]

def hnf_rows(rows):
    """integer row HNF (upper triangular, positive pivots), rows may be dependent."""
    R = [list(r) for r in rows if any(r)]
    n = len(rows[0]); out = []
    for col in range(n):
        while True:
            nz = [x for x in R if x[col] != 0]
            if len(nz) <= 1: break
            p = min(nz, key=lambda x: abs(x[col]))
            for x in nz:
                if x is not p:
                    q = x[col] // p[col]
                    for k in range(n): x[k] -= q * p[k]
            R = [x for x in R if any(x)]
        nz = [x for x in R if x[col] != 0]
        if nz:
            p = nz[0]; R.remove(p)
            if p[col] < 0: p = [-t for t in p]
            out.append(p)
    # reduce above
    for i in range(len(out)):
        piv = next(k for k in range(n) if out[i][k])
        for j in range(i):
            q = out[j][piv] // out[i][piv]
            if q: out[j] = [a - q*b for a, b in zip(out[j], out[i])]
    return out

class Disc:
    """A = O^3 / G O^3 (identified with F^#/F via x -> G^{-1} x), b(x,y) = x^T G^{-1} y mod O."""
    def __init__(s, D, G):
        s.D = D; s.G = G; w = omega(D); s.w = w
        one = QF(D, 1, 0); z = QF(D, 0, 0)
        s.basis = []
        for i in range(3):
            for c in (one, w):
                s.basis.append([c if k == i else z for k in range(3)])
        s.Gi = inv3(G)
        # Z-matrix of G: columns = coords of G*basis_j
        cols = []
        for b in s.basis:
            v = [sum((G[i][k]*b[k] for k in range(3)), z) for i in range(3)]
            row = []
            for x in v: row += [int(t) for t in coords(D, x)]
            cols.append(row)
        s.H = hnf_rows(cols)            # rows span G O^3 in Z^6
        assert len(s.H) == 6
        s.N = 1
        for i in range(6): s.N *= s.H[i][i]
        # b-matrices
        den = 1; B0 = [[None]*6 for _ in range(6)]; B1 = [[None]*6 for _ in range(6)]
        for a in range(6):
            for c in range(6):
                val = sum((s.basis[a][i]*s.Gi[i][j]*s.basis[c][j] for i in range(3) for j in range(3)), z)
                c0, c1 = coords(D, val); B0[a][c] = c0; B1[a][c] = c1
                den = lcm(den, lcm(c0.denominator, c1.denominator))
        s.den = den
        s.B0 = [[int(x*den) for x in r] for r in B0]; s.B1 = [[int(x*den) for x in r] for r in B1]
        # omega action on Z^6
        W = []
        for b in s.basis:
            v = [w*x for x in b]; row = []
            for x in v: row += [int(t) for t in coords(D, x)]
            W.append(row)
        s.W = W   # W[j] = coords of omega*basis_j
    def red(s, y):
        y = list(y)
        for i in range(6):
            q = y[i] // s.H[i][i]
            if q:
                for k in range(i, 6): y[k] -= q * s.H[i][k]
        return tuple(y)
    def add(s, y, z): return s.red([a+b for a, b in zip(y, z)])
    def mulint(s, y, m): return s.red([a*m for a in y])
    def wmul(s, y): return s.red([sum(y[j]*s.W[j][k] for j in range(6)) for k in range(6)])
    def bint(s, y, z):
        d = s.den
        t0 = sum(y[a]*s.B0[a][c]*z[c] for a in range(6) if y[a] for c in range(6) if z[c])
        if t0 % d: return False
        t1 = sum(y[a]*s.B1[a][c]*z[c] for a in range(6) if y[a] for c in range(6) if z[c])
        return t1 % d == 0
    def zspan(s, gens):
        zero = (0,)*6; S = {zero}; fr = [zero]
        while fr:
            nx = []
            for e in fr:
                for g in gens:
                    f = s.add(e, g)
                    if f not in S: S.add(f); nx.append(f)
            fr = nx
        return S
    def ospan(s, gens):
        g2 = []
        for g in gens: g2 += [g, s.wmul(g)]
        return s.zspan(g2)

def factor_int(n):
    out = {}; p = 2
    while p*p <= n:
        while n % p == 0: out[p] = out.get(p, 0)+1; n //= p
        p += 1 if p == 2 else 2
    if n > 1: out[n] = out.get(n, 0)+1
    return out

def max_iso_local(Dm, p, cap=300000):
    """all maximal isotropic O-submodules of the p-primary part A_p; returns list of generator lists, or None if too big."""
    N = Dm.N; v = 0; m = N
    while m % p == 0: m //= p; v += 1
    if v == 0: return [[]]
    if v == 1: return [[]]       # A_p = Z/p: no nonzero isotropic element (b nondegenerate)
    if p**v > cap: return None
    gens = []
    for i in range(6):
        e = [0]*6; e[i] = 1
        g = Dm.mulint(e, m)
        if any(g): gens.append(g)
    Ap = Dm.zspan(gens)
    assert len(Ap) == p**v
    iso = [y for y in Ap if any(y) and Dm.bint(y, y)]
    if not iso: return [[]]
    res = []; seen = set()
    def dfs(S, gl):
        ext = False
        for y in iso:
            if y in S: continue
            if all(Dm.bint(y, g) for g in gl):
                ext = True
                T = Dm.ospan(gl + [y]); key = frozenset(T)
                if key in seen: continue
                seen.add(key); dfs(T, gl + [y])
        if not ext: res.append(gl)
    dfs({(0,)*6}, [])
    return res

def overlattice_basis(Dm, gens):
    """Z-basis (6 vectors in K^3) of N = O^3 + G^{-1}(O-span gens)."""
    D = Dm.D; w = Dm.w; z = QF(D, 0, 0)
    vecs = [list(b) for b in Dm.basis]
    for g in gens:
        x = [z]*3
        for a in range(6):
            if g[a]: x = [x[k] + Dm.basis[a][k]*g[a] for k in range(3)]
        y = [sum((Dm.Gi[i][j]*x[j] for j in range(3)), z) for i in range(3)]
        vecs.append(y); vecs.append([w*t for t in y])
    rows = []
    for v in vecs:
        r = []
        for x in v: r += list(coords(D, x))
        rows.append(r)
    den = 1
    for r in rows:
        for x in r: den = lcm(den, x.denominator)
    H = hnf_rows([[int(x*den) for x in r] for r in rows])
    assert len(H) == 6
    out = []
    for h in H:
        out.append(tuple(QF(D, F(h[2*k], den), 0) + w*F(h[2*k+1], den) for k in range(3)))
    return out

def all_max_overlattices(D, G, cap=300000):
    Dm = Disc(D, G)
    fac = factor_int(Dm.N)
    choices = []
    for p in sorted(fac):
        r = max_iso_local(Dm, p, cap)
        if r is None: return Dm, None
        choices.append(r)
    out = []
    for combo in itertools.product(*choices):
        gl = [g for part in combo for g in part]
        out.append(gl)
    return Dm, out
