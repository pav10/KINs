"""p-neighbours (p split, p odd) of a classical O-lattice of rank r given by a Z-basis in K^r and Gram G.
Lattice data: (G, basis) with basis = list of 2r vectors (tuples of QF).  Pure Python, exact."""
from tern import *
from math import gcd
def coords(v):          # K^r vector -> Q^{2r} (a, b) parts in 1, sqrt D
    out = []
    for c in v: out += [F(c.a), F(c.b)]
    return out
def from_coords(D, x):
    return tuple(QF(D, x[2*k], x[2*k+1]) for k in range(len(x)//2))
def hnf_rows(rows):
    """HNF (row style) of integer rows; returns nonzero rows."""
    A = [r[:] for r in rows]; m = len(A); n = len(A[0]); piv = 0; out = []
    for col in range(n):
        # gcd reduce column among rows piv..m
        while True:
            nz = [i for i in range(piv, m) if A[i][col] != 0]
            if not nz: break
            i0 = min(nz, key=lambda i: abs(A[i][col]))
            A[piv], A[i0] = A[i0], A[piv]
            done = True
            for i in range(piv + 1, m):
                if A[i][col]:
                    q = A[i][col] // A[piv][col]
                    A[i] = [A[i][k] - q * A[piv][k] for k in range(n)]
                    if A[i][col]: done = False
            if done: break
        if any(A[i][col] for i in range(piv, m)):
            if A[piv][col] < 0: A[piv] = [-x for x in A[piv]]
            piv += 1
            if piv == m: break
    return [r for r in A[:piv] if any(r)]
def zbasis(D, vecs):
    X = [coords(v) for v in vecs]
    den = 1
    for x in X:
        for c in x: den = den * c.denominator // gcd(den, c.denominator)
    H = hnf_rows([[int(c * den) for c in x] for x in X])
    return [from_coords(D, [F(c, den) for c in h]) for h in H]
def red_mod_p(z, p, c):  # O -> O/P = F_p, P = (p, omega - c); z in O
    D = z.D; w = omega(D)
    # z = u + v*omega
    if D % 4 == 1:
        v = 2 * z.b; u = z.a - z.b
    else:
        v = z.b; u = z.a
    assert F(u).denominator == 1 and F(v).denominator == 1
    return (int(u) + int(v) * c) % p
def ov(z):
    D = z.D
    if D % 4 == 1: return int(z.a - z.b), int(2 * z.b)
    return int(z.a), int(z.b)
def split_primes(D, ps):
    out = []
    for p in ps:
        if D % p == 0: continue
        # min poly of omega: x^2 - x - (D-1)/4  or x^2 - D
        roots = [c for c in range(p) if ((c*c - c - (D-1)//4) if D % 4 == 1 else (c*c - D)) % p == 0]
        if len(roots) == 2: out.append((p, roots[0], roots[1]))
    return out
def lift_root(D, p, c, k):
    f = (lambda x: x*x - x - (D-1)//4) if D % 4 == 1 else (lambda x: x*x - D)
    fp = (lambda x: 2*x - 1) if D % 4 == 1 else (lambda x: 2*x)
    m = p
    for _ in range(k - 1):
        m2 = m * p
        c = (c - f(c) * pow(fp(c), -1, m2)) % m2; m = m2
    return c
def neighbours(D, G, basis, p, c, cbar):
    """all P-neighbours, P = (p, omega - c), of a lattice unimodular at P."""
    r = len(G); n = len(basis); w = omega(D)
    c2 = lift_root(D, p, c, 2)
    def val2(z):  # z in O -> Z/p^2 image under omega -> c2
        u, v = ov(z); return (u + v * c2) % (p * p)
    Bm = [[bform(G, basis[a], basis[b]) for b in range(n)] for a in range(n)]
    # M/PM: choose O-module structure: work with Z-coords mod p of vectors; x in M as int vector (len n)
    def vec(xs):
        v = [QF(D, 0, 0)] * r
        for a in range(n):
            if xs[a]: v = [v[k] + basis[a][k] * xs[a] for k in range(r)]
        return tuple(v)
    def Bx(xs, ys):
        s = QF(D, 0, 0)
        for a in range(n):
            if xs[a] == 0: continue
            for b in range(n):
                if ys[b]: s = s + Bm[a][b] * (xs[a] * ys[b])
        return s
    # enumerate x in Z^n mod p with Q(x) in P, up to F_p^* scaling and up to PM (PM has index p^r in M:
    # M/PM = F_p^r).  Simplest: enumerate all x mod p (p^n), keep classes mod PM via the F_p-linear map
    # M/pM -> M/PM; PM/pM = kernel.  We compute image coordinates by reduction.
    import itertools
    # O/P-linear coordinates of M/PM: pick an O-basis? use the map psi: Z^n -> (O/P)^r of coordinates in a
    # K-basis is not well defined for non-free M; instead dedupe neighbours by their HNF.
    seen = set(); outs = []
    # PM: generators (omega - c) * b_a and p * b_a
    for xs in itertools.product(range(p), repeat=n):
        if not any(xs): continue
        q = Bx(xs, xs)
        if red_mod_p(q, p, c) != 0: continue
        # need some y with B(x,y) not in P (unimodular at P => exists unless x in PM)
        ys = None
        for a in range(n):
            e = [0] * n; e[a] = 1
            b = red_mod_p(Bx(xs, e), p, c)
            if b: ys = e; bb = b; break
        if ys is None: continue          # x in PM (or radical)
        A = (val2(q) // p) % p if val2(q) % p == 0 else None
        assert A is not None
        lam = (-A * pow(2 * bb, -1, p)) % p
        x = [xs[k] + lam * p * ys[k] for k in range(n)]
        assert val2(Bx(x, x)) == 0
        # M_x = {y : B(x,y) in P}
        phi = [red_mod_p(Bx(x, [int(a == k) for a in range(n)]), p, c) for k in range(n)]
        k0 = next(k for k in range(n) if phi[k]); inv = pow(phi[k0], -1, p)
        gens = []
        e = lambda k: [int(a == k) for a in range(n)]
        gens.append([p * t for t in e(k0)])
        for k in range(n):
            if k == k0: continue
            f = (phi[k] * inv) % p
            gens.append([e(k)[a] - f * e(k0)[a] for a in range(n)])
        V = [vec(g) for g in gens]
        xv = vec(x)
        pinv2 = (w - QF(D, cbar, 0)) * QF(D, F(1, p), 0)   # P^{-1} = Z + Z (omega - cbar)/p
        V.append(tuple(t * QF(D, F(1, p), 0) * QF(D, 1, 0) for t in xv) if False else tuple(xv))
        V.append(tuple(pinv2 * t for t in xv))
        Bz = zbasis(D, V)
        key = tuple(tuple((t.a, t.b) for t in v) for v in Bz)
        if key in seen: continue
        seen.add(key); outs.append(Bz)
    return outs
def is_classical(G, basis):
    n = len(basis)
    return all(bform(G, basis[a], basis[b]).is_integral() for a in range(n) for b in range(a, n))

def _rank_basis_mod_p(rows, p):
    """indices of a maximal set of independent rows mod p (greedy)."""
    basis = []; piv = []
    sel = []
    for idx, r in enumerate(rows):
        v = [x % p for x in r]
        for (pc, b) in zip(piv, basis):
            if v[pc]:
                f = v[pc]; v = [(v[k] - f * b[k]) % p for k in range(len(v))]
        nz = next((k for k in range(len(v)) if v[k]), None)
        if nz is None: continue
        inv = pow(v[nz], -1, p); v = [(x * inv) % p for x in v]
        basis.append(v); piv.append(nz); sel.append(idx)
    return sel
def neighbours_fast(D, G, basis, p, c, cbar):
    import itertools
    r = len(G); n = len(basis); w = omega(D)
    c2 = lift_root(D, p, c, 2)
    def val2(z):
        u, v = ov(z); return (u + v * c2) % (p * p)
    Bm = [[bform(G, basis[a], basis[b]) for b in range(n)] for a in range(n)]
    Bp = [[red_mod_p(Bm[a][b], p, c) for b in range(n)] for a in range(n)]
    sel = _rank_basis_mod_p(Bp, p)          # rows of Bp independent mod p -> complement of radical
    assert len(sel) == r, ("not unimodular at P?", len(sel))
    def vec(xs):
        v = [QF(D, 0, 0)] * r
        for a in range(n):
            if xs[a]: v = [v[k] + basis[a][k] * xs[a] for k in range(r)]
        return tuple(v)
    def Bx(xs, ys):
        s = QF(D, 0, 0)
        for a in range(n):
            if xs[a] == 0: continue
            for b in range(n):
                if ys[b]: s = s + Bm[a][b] * (xs[a] * ys[b])
        return s
    seen = set(); outs = []
    for co in itertools.product(range(p), repeat=r):
        nzc = next((k for k in range(r) if co[k]), None)
        if nzc is None or co[nzc] != 1: continue      # projective
        xs = [0] * n
        for k, idx in enumerate(sel): xs[idx] = co[k]
        if sum(Bp[a][b] * xs[a] * xs[b] for a in range(n) for b in range(n)) % p: continue
        phi = [sum(xs[a] * Bp[a][k] for a in range(n)) % p for k in range(n)]
        k0 = next(k for k in range(n) if phi[k])
        q = Bx(xs, xs); A = (val2(q) // p) % p; assert val2(q) % p == 0
        lam = (-A * pow(2 * phi[k0], -1, p)) % p
        x = [xs[k] + (lam * p if k == k0 else 0) for k in range(n)]
        assert val2(Bx(x, x)) == 0
        inv = pow(phi[k0], -1, p)
        e = lambda k: [int(a == k) for a in range(n)]
        gens = [[p * t for t in e(k0)]]
        for k in range(n):
            if k != k0:
                f = (phi[k] * inv) % p; gens.append([e(k)[a] - f * e(k0)[a] for a in range(n)])
        V = [vec(g) for g in gens]; xv = vec(x)
        pinv2 = (w - QF(D, cbar, 0)) * QF(D, F(1, p), 0)
        V.append(xv); V.append(tuple(pinv2 * t for t in xv))
        Bz = zbasis(D, V)
        key = tuple(tuple((t.a, t.b) for t in v) for v in Bz)
        if key in seen: continue
        seen.add(key); outs.append(Bz)
    return outs
