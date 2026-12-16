"""Self-adjoint matrix model for s = 1 fields.
O = Z[eps], eps^2 = m eps + 1, Delta = m^2 + 4 (fundamental), delta = 1/(eps sqrt Delta).
Edge values 1 + t eps = eps (y + sqrt Delta)/2, y = 2t - m.
Unimodular classical binary M  <->  Y in Sym_4(Z), Y^2 = Delta I, tr Y = 0, Y = m I mod 2
(up to signed permutations); values = diagonal of Y.
k = 3 (non-unimodular, T = I_3 + <c>):  G = diag(1,1,1,c), GY symmetric, Y^T G Y = Delta G.
"""
from fractions import Fraction as F
from math import isqrt
import itertools, sys


def sqrt_rat(x):
    if x < 0:
        return None
    n, d = x.numerator, x.denominator
    a, b = isqrt(n), isqrt(d)
    return F(a, b) if a * a == n and b * b == d else None


def is_square(a, b, Dl):
    """a + b sqrt(Dl) a square in Q(sqrt Dl)?"""
    N = a * a - b * b * Dl
    r = sqrt_rat(N)
    if r is None:
        return False
    for sg in (1, -1):
        p2 = (a + sg * r) / 2
        p = sqrt_rat(p2)
        if p is None or p == 0:
            if p2 == 0 and b == 0:
                q2 = a / Dl
                if sqrt_rat(q2) is not None:
                    return True
            continue
        q = F(b) / (2 * p)
        if p * p + q * q * Dl == a:
            return True
    return False


def mul(x, y, Dl):
    return (x[0] * y[0] + x[1] * y[1] * Dl, x[0] * y[1] + x[1] * y[0])


def alpha(y, m):
    """(y + sqrt Delta)/2 * eps, in (a, b) with sqrt Delta basis."""
    Dl = m * m + 4
    return mul((F(y, 2), F(1, 2)), (F(m, 2), F(1, 2)), Dl)


def nclasses(ys, m):
    Dl = m * m + 4
    reps = []
    for y in set(ys):
        a = alpha(y, m)
        if not any(is_square(*mul(a, r, Dl), Dl) for r in reps):
            reps.append(a)
    return len(reps)


def class_partition(ys, m):
    Dl = m * m + 4
    reps = []
    for y in sorted(set(ys)):
        a = alpha(y, m)
        for r in reps:
            if is_square(*mul(alpha(r[0], m), a, Dl), Dl):
                r.append(y)
                break
        else:
            reps.append([y])
    return reps


def vecs(Dl, first_par, others_even=True, n=4):
    """all integer vectors of length n with squared norm Dl, v0 = first_par mod 2, others even."""
    out = []
    R = isqrt(Dl)
    def rec(pref, rem):
        i = len(pref)
        if i == n:
            if rem == 0:
                out.append(tuple(pref))
            return
        r = isqrt(rem)
        for x in range(-r, r + 1):
            if i == 0 and (x - first_par) % 2:
                continue
            if i > 0 and x % 2:
                continue
            rec(pref + [x], rem - x * x)
    rec([], Dl)
    return out


def unimodular_diags(m):
    """All diagonal multisets (sorted tuples) of Y in Sym_4(Z), Y^2 = Delta, tr 0, Y = m mod 2."""
    Dl = m * m + 4
    res = set()
    # row i: (Y_i0..Y_i3) with Y_ii = m mod 2 and off-diagonal even
    # row 0
    rows0 = vecs(Dl, m % 2)
    # for row k, coordinate k has parity m, others even; generate by norm
    sqs = {}
    for r0 in rows0:
        y0, a, b, c = r0
        if y0 < 0:
            continue  # Y -> -Y? not a symmetry (changes values y->-y = Galois). keep both? see below
        # row1 = (a, y1, d, e)
        rem1 = Dl - a * a
        for y1 in range(-isqrt(rem1), isqrt(rem1) + 1):
            if (y1 - m) % 2:
                continue
            rem2 = rem1 - y1 * y1
            for d in range(-isqrt(rem2), isqrt(rem2) + 1, 1):
                if d % 2:
                    continue
                e2 = rem2 - d * d
                e = isqrt(e2)
                if e * e != e2 or e % 2:
                    continue
                for e_ in {e, -e}:
                    if y0 * a + a * y1 + b * d + c * e_ != 0:
                        continue
                    # row2 = (b, d, y2, f), row3 = (c, e_, f, y3), y3 = -y0-y1-y2
                    rem3 = Dl - b * b - d * d
                    for y2 in range(-isqrt(max(rem3, 0)), isqrt(max(rem3, 0)) + 1):
                        if (y2 - m) % 2:
                            continue
                        f2 = rem3 - y2 * y2
                        if f2 < 0:
                            continue
                        f = isqrt(f2)
                        if f * f != f2 or f % 2:
                            continue
                        for f_ in {f, -f}:
                            y3 = -y0 - y1 - y2
                            Y = [[y0, a, b, c], [a, y1, d, e_], [b, d, y2, f_], [c, e_, f_, y3]]
                            ok = all(sum(Y[i][k] * Y[k][j] for k in range(4)) == (Dl if i == j else 0)
                                     for i in range(4) for j in range(4))
                            if ok:
                                res.add(tuple(sorted((y0, y1, y2, y3))))
    # Galois: Y -> -Y also valid (sigma), add negatives
    res |= {tuple(sorted(-x for x in t)) for t in res}
    return res


def k3_diags(m):
    """k = 3 lattices: T = I_3 + <c>, c >= 2.  Return set of (c, sorted (y1,y2,y3), z)."""
    Dl = m * m + 4
    out = set()
    # column 4 of Y: (c w1, c w2, c w3, z), c|w|^2 + z^2 = Dl.
    # columns j<=3: (A_1j, A_2j, A_3j, w_j), sum_i A_ij^2 + c w_j^2 = Dl; A symmetric.
    # Y^T G Y = Dl G <=> columns G-orthogonal.  parity: X = (Y+m)/2 integral.
    for z in range(-isqrt(Dl), isqrt(Dl) + 1):
        if (z - m) % 2:
            continue
        R = Dl - z * z
        for c in range(2, R + 1):
            if R % c:
                continue
            W2 = R // c
            # w vectors (even entries) with |w|^2 = W2
            ws = []
            r = isqrt(W2)
            for w1 in range(-r, r + 1, 1):
                if w1 % 2: continue
                for w2 in range(-r, r + 1):
                    if w2 % 2: continue
                    w3s = W2 - w1 * w1 - w2 * w2
                    if w3s < 0: continue
                    w3 = isqrt(w3s)
                    if w3 * w3 == w3s and w3 % 2 == 0:
                        for w3_ in {w3, -w3}:
                            ws.append((w1, w2, w3_))
            for w in ws:
                # A symmetric 3x3 with A^2 + c w w^T = Dl I, tr A = -z, A = m mod 2 on diag, even off
                # rows of A: |A_i|^2 = Dl - c w_i^2
                # enumerate row 0 of A
                for A0 in vecs3(Dl - c * w[0] ** 2, m):
                    a00, a01, a02 = A0
                    for a11 in range(-isqrt(max(Dl - c * w[1] ** 2 - a01 * a01, 0)),
                                     isqrt(max(Dl - c * w[1] ** 2 - a01 * a01, 0)) + 1):
                        if (a11 - m) % 2: continue
                        rr = Dl - c * w[1] ** 2 - a01 * a01 - a11 * a11
                        if rr < 0: continue
                        a12 = isqrt(rr)
                        if a12 * a12 != rr or a12 % 2: continue
                        for a12_ in {a12, -a12}:
                            a22 = -z - a00 - a11
                            A = [[a00, a01, a02], [a01, a11, a12_], [a02, a12_, a22]]
                            Y = [A[0] + [c * w[0]], A[1] + [c * w[1]], A[2] + [c * w[2]],
                                 [w[0], w[1], w[2], z]]
                            ok = all(sum(Y[i][k] * Y[k][j] for k in range(4)) == (Dl if i == j else 0)
                                     for i in range(4) for j in range(4))
                            if ok:
                                out.add((c, tuple(sorted((a00, a11, a22))), z))
    return out


def vecs3(N, m):
    out = []
    if N < 0:
        return out
    r = isqrt(N)
    for x in range(-r, r + 1):
        if (x - m) % 2: continue
        for y in range(-r, r + 1):
            if y % 2: continue
            z2 = N - x * x - y * y
            if z2 < 0: continue
            z = isqrt(z2)
            if z * z == z2 and z % 2 == 0:
                for z_ in {z, -z}:
                    out.append((x, y, z_))
    return out


if __name__ == "__main__":
    for m in map(int, sys.argv[1:]):
        Dl = m * m + 4
        U = unimodular_diags(m)
        bu = max((nclasses(t, m), t) for t in U) if U else (0, None)
        K3 = k3_diags(m)
        b3 = max((nclasses(t[1], m), t) for t in K3) if K3 else (0, None)
        print(m, Dl, "unimod:", len(U), bu, class_partition(bu[1], m) if bu[1] else None,
              "| k3:", len(K3), b3, flush=True)


def unimodular_Ys(m, want=None, limit=3):
    """return up to `limit` explicit Y with given sorted diagonal (brute, row0 y0>=0)."""
    Dl = m * m + 4
    out = []
    for r0 in vecs(Dl, m % 2):
        y0, a, b, c = r0
        rem1 = Dl - a * a
        for y1 in range(-isqrt(rem1), isqrt(rem1) + 1):
            if (y1 - m) % 2: continue
            rem2 = rem1 - y1 * y1
            for d in range(-isqrt(rem2), isqrt(rem2) + 1):
                if d % 2: continue
                e2 = rem2 - d * d; e = isqrt(e2)
                if e * e != e2 or e % 2: continue
                for e_ in {e, -e}:
                    if y0 * a + a * y1 + b * d + c * e_: continue
                    rem3 = Dl - b * b - d * d
                    for y2 in range(-isqrt(max(rem3, 0)), isqrt(max(rem3, 0)) + 1):
                        if (y2 - m) % 2: continue
                        f2 = rem3 - y2 * y2
                        if f2 < 0: continue
                        f = isqrt(f2)
                        if f * f != f2 or f % 2: continue
                        for f_ in {f, -f}:
                            y3 = -y0 - y1 - y2
                            Y = [[y0, a, b, c], [a, y1, d, e_], [b, d, y2, f_], [c, e_, f_, y3]]
                            if all(sum(Y[i][k] * Y[k][j] for k in range(4)) == (Dl if i == j else 0)
                                   for i in range(4) for j in range(4)):
                                if want is None or tuple(sorted((y0, y1, y2, y3))) == want:
                                    out.append(Y)
                                    if len(out) >= limit: return out
    return out
