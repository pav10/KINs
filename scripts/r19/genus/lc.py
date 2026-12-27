import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Line-count check for Theorem C (R19/NM).  For a classical binary M = O e1 + O e2 (Gram [[A,B],[B,C]])
over K = Q(sqrt D), D = 2,3 mod 4:
  L_bf(T) := #{K-lines l : l contains z in M with N(Q(z)) < T}            (brute force, unit-normalized FP)
  Sup(T)  := 2 + sum_{beta != 0 in ellipse} d(|k_beta|)                   (cone-point superset of Prop C.2)
  Bnd(T)  := 2 + d*(T) (pi T nu / (2 sqrt(D N det)) + 3.05 sqrt(T nu) / N(det)^{1/4} + 1)   (Prop C.2 bound,
             here with d*(T) replaced by max d(|k|) actually met, and #beta bounded by Lemma C.1)
Checks L_bf <= Sup and #beta <= Lemma C.1 bound.  Any violation refutes Prop C.2 / Lemma C.1 as written.
usage: python3 lc.py D A0 A1 B0 B1 C0 C1 T
"""
import sys, math
sys.path.insert(0, (_R + '/src'))
from fractions import Fraction as Fr
from lattice import enum_short
from rqf import fundamental_unit

def nrm(D, u): return u[0]*u[0] - D*u[1]*u[1]
def mul(D, u, v): return (u[0]*v[0] + D*u[1]*v[1], u[0]*v[1] + u[1]*v[0])
def ndiv(n):
    n = abs(n); c = 0; i = 1
    while i * i <= n:
        if n % i == 0: c += 1 if i * i == n else 2
        i += 1
    return c

def run(D, A, B, C, T):
    eps = fundamental_unit(D)[0]; e = float(eps.a) + float(eps.b) * math.sqrt(D)
    sD = math.sqrt(D)
    # trace Gram on Z-basis b = (e1, sD e1, e2, sD e2): Q(z) = A x^2 + 2Bxy + C y^2
    Kb = [((1,0),(0,0)), ((0,1),(0,0)), ((0,0),(1,0)), ((0,0),(0,1))]
    def Bf(z, w):
        (x, y), (u, v) = z, w
        t1 = mul(D, A, mul(D, x, u)); t2 = mul(D, B, ((mul(D, x, v)[0] + mul(D, y, u)[0]), (mul(D, x, v)[1] + mul(D, y, u)[1])))
        t3 = mul(D, C, mul(D, y, v))
        return (t1[0] + t2[0] + t3[0], t1[1] + t2[1] + t3[1])
    Tg = [[2 * Bf(Kb[i], Kb[j])[0] for j in range(4)] for i in range(4)]
    cap = math.sqrt(T) * (e + 1 / e) * 1.0001 + 1
    lines = set()
    for nv, v in enum_short(Tg, cap):
        z = ((v[0], v[1]), (v[2], v[3]))
        q = Bf(z, z)
        n = nrm(D, q)
        if n <= 0 or n >= T: continue
        x, y = z
        if y == (0, 0): lines.add('inf'); continue
        ny = nrm(D, y); num = mul(D, x, (y[0], -y[1]))
        a, b = Fr(num[0], ny), Fr(num[1], ny)
        lines.add((a, b))
    Lbf = len(lines)
    # cone superset: e1 basis vector, f = A e2 - B e1, F = A det, xi = x + yB/A, eta = y/A
    det = (mul(D, A, C)[0] - mul(D, B, B)[0], mul(D, A, C)[1] - mul(D, B, B)[1])
    F = mul(D, A, det)
    NA = nrm(D, A); Ndet = nrm(D, det)
    A1 = A[0] + A[1]*sD; A2 = A[0] - A[1]*sD; F1 = F[0] + F[1]*sD; F2 = F[0] - F[1]*sD
    # beta in N(A)^{-1} n, n = A O + B O ; enumerate gamma = N(A) beta in n (sublattice of O, Z-basis from 4 gens)
    gens = [A, (A[1]*D, A[0]), B, (B[1]*D, B[0])]
    # HNF of gens in Z^2 (coords (p,q) of p + q sD)
    import itertools
    rows = [list(g) for g in gens]
    def hnf(rows):
        rows = [r for r in rows if any(r)]
        while sum(1 for r in rows if r[0]) > 1:
            rows.sort(key=lambda r: (r[0] == 0, abs(r[0])))
            p = rows[0]
            rows = [p] + [[r[0] - (r[0] // p[0]) * p[0], r[1] - (r[0] // p[0]) * p[1]] if r[0] else r for r in rows[1:]]
            rows = [r for r in rows if any(r)]
        p = [r for r in rows if r[0]][0]; g2 = 0
        for r in rows:
            if not r[0]: g2 = math.gcd(g2, r[1])
        return p, g2
    p, g2 = hnf(rows)
    Nn = abs(p[0] * g2)              # [O : n]
    nu = Fr(NA, Nn) if True else None  # nu = N(A)/N(n)
    # beta = gamma / N(A); ellipse: A1 F2 b1^2 + A2 F1 b2^2 < T
    w1 = A1 * F2; w2 = A2 * F1
    nb = 0; sup = 2; dmax = 1
    # enumerate gamma = m*p + j*(0,g2): gamma1 = m p0 + (m p1 + j g2) sD
    R1 = NA * math.sqrt(T / w1) + 1; R2 = NA * math.sqrt(T / w2) + 1
    mmax = int((R1 + R2) / (2 * abs(p[0]) ) ) + 2
    NL = Fr(Nn, NA * NA)   # N(L) for L = N(A)^{-1} n
    for m in range(-mmax, mmax + 1):
        # gamma1 = m p0 + (m p1 + j g2) sD in [-R1, R1]
        lo = math.floor(((-R1 - m*p[0]) / sD - m*p[1]) / g2) - 1
        hi = math.ceil(((R1 - m*p[0]) / sD - m*p[1]) / g2) + 1
        for j in range(lo, hi + 1):
            g = (m * p[0], m * p[1] + j * g2)
            if g == (0, 0): continue
            b1 = (g[0] + g[1]*sD) / NA; b2 = (g[0] - g[1]*sD) / NA
            if w1 * b1 * b1 + w2 * b2 * b2 < T:
                nb += 1
                k = Fr(nrm(D, g), NA * NA) / NL
                assert k.denominator == 1
                dk = ndiv(int(k)); sup += dk; dmax = max(dmax, dk)
    C1 = math.pi * T * float(nu) / (2 * math.sqrt(D * Ndet)) + 3.05 * math.sqrt(T * float(nu)) / Ndet ** 0.25 + 1
    return dict(D=D, T=T, Ndet=Ndet, nu=str(nu), Lbf=Lbf, Sup=sup, nbeta=nb, C1=round(C1, 1), dmax=dmax,
                ok=(Lbf <= sup and nb <= C1))

if __name__ == "__main__":
    a = list(map(int, sys.argv[1:]))
    print(run(a[0], (a[1], a[2]), (a[3], a[4]), (a[5], a[6]), a[7]))
