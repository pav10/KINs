# Independent referee check (not using PN code) of Lemmas I1, W, R, E, G1 and Y0 for all squarefree
# D = 2,3 mod 4 in [lo, hi): s even and odd, N eps = +-1.  Exact integer arithmetic.
import sys
from math import isqrt
import cypari2
pari = cypari2.Pari()

def sqfree_ok(D):
    return all(e == 1 for e in [int(x) for x in pari.factor(D)[1]])

def cf(D):
    r = isqrt(D); a, P, Q = [r], [0], [1]
    while True:
        p = a[-1]*Q[-1] - P[-1]; q = (D - p*p)//Q[-1]
        P.append(p); Q.append(q); a.append((p + r)//q)
        if q == 1: return a, P, Q

def omega(n):
    return len(pari.factor(n)[0]) if n > 1 else 0

def sqk(n):
    f = pari.factor(n); k = 1
    for pr, e in zip(f[0], f[1]):
        if int(e) % 2: k *= int(pr)
    return k

def rho(n, D):
    return sum(1 for u in range(n) if (u*u - D) % n == 0)

def is_sq_K(a, b, D):
    # a + b sqrt D a square in K (a,b integers; element of O)
    N = a*a - D*b*b
    if N < 0: return False
    c = isqrt(N)
    if c*c != N: return False
    for s in (c, -c):
        if (a + s) % 2: continue
        u2 = (a + s)//2
        if u2 < 0: continue
        u = isqrt(u2)
        if u*u != u2 or u == 0: continue
        if b % (2*u) == 0:
            v = b//(2*u)
            if u*u + D*v*v == a and 2*u*v == b: return True
    return False

lo, hi = int(sys.argv[1]), int(sys.argv[2])
bad = dict(I1=0, W=0, R=0, E=0, G1=0, Y0=0); nf = 0; worst = 0.0; nodd = 0
for D in range(max(lo, 2), hi):
    if D % 4 not in (2, 3) or not sqfree_ok(D): continue
    nf += 1
    a, P, Q = cf(D); s = len(a) - 1
    sE = s if s % 2 == 0 else 2*s
    nodd += s % 2
    # extend periodic data to 2s
    def A(k): return a[0] if k == 0 else a[(k - 1) % s + 1]
    def PP(k): return P[(k - 1) % s + 1] if k >= 1 else 0
    def QQ(k): return Q[k % s] if k >= 0 else None
    # convergents alpha_k = p_k + q_k sqrt D, k = -1 .. sE
    pk = {-1: 1, 0: a[0]}; qk = {-1: 0, 0: 1}
    for k in range(1, sE + 2):
        pk[k] = A(k)*pk[k-1] + pk[k-2]; qk[k] = A(k)*qk[k-1] + qk[k-2]
    # eps
    if s % 2 == 0: ex, ey = pk[s-1], qk[s-1]
    else: ex, ey = pk[s-1], qk[s-1]
    Neps = ex*ex - D*ey*ey
    assert abs(Neps) == 1 and (Neps == 1) == (s % 2 == 0)
    Xi = [(1, 0)] + ([(ex, ey)] if Neps == 1 else [])
    elems = []   # (x, y, N, u, Qn, j)
    seen = set()
    for j in range(0, sE, 2):
        for t in range(A(j + 1)):
            x = pk[j-1] + t*pk[j]; y = qk[j-1] + t*qk[j]
            N = x*x - D*y*y
            Qn = QQ(j + 1); Pn = PP(j + 1); u = Qn*t - Pn
            if Qn*N != D - u*u or N <= 0 or x <= 0: bad['I1'] += 1
            # W: Q < sqrt D - u  <=> (sqrt D > Q+u): (Q+u)<0 or (Q+u)^2 < D
            if not ((Qn + u < 0) or (Qn + u)**2 < D): bad['W'] += 1
            if not (u < 0 or u*u < D): bad['W'] += 1   # u > -sqrt D
            if (u, N) in seen: bad['G1'] += 1
            seen.add((u, N))
            elems.append((x, y, N, u, Qn, j))
    byN = {}
    for e in elems: byN[e[2]] = byN.get(e[2], 0) + 1
    for n, c in byN.items():
        if c > rho(n, D): bad['R'] += 1
    cq = {}
    for k in range(1, s + 1): cq[Q[k]] = cq.get(Q[k], 0) + 1
    for q, c in cq.items():
        if c > rho(q, D): bad['E'] += 1
    # Y0: I2 elements (xi * beta), grouped by a0 = sqfree kernel of N, square classes mod K^x2
    if D < 2500:
        bnf = pari.bnfinit(pari('x^2-%d' % D), 1)
        cyc = [int(c) for c in bnf.bnf_get_cyc()]
        c2 = 2 ** sum(1 for c in cyc if c % 2 == 0)
        groups = {}
        for (x, y, N, u, Qn, j) in elems:
            for (xx, yy) in Xi:
                gx, gy = x*xx + D*y*yy, x*yy + y*xx
                groups.setdefault(sqk(N), []).append((gx, gy))
        for a0, L in groups.items():
            reps = []
            for (gx, gy) in L:
                if not any(is_sq_K(gx*rx + D*gy*ry, gx*ry + gy*rx, D) for (rx, ry) in reps):
                    reps.append((gx, gy))
            b = 2 ** omega(a0) * c2 * len(Xi)
            if len(reps) > b: bad['Y0'] += 1; print('Y0 VIOL', D, a0, len(reps), b)
            worst = max(worst, len(reps) / b)
            if len(reps) == b and b >= 8: print("EQ", D, a0, b, c2, len(Xi))
print('fields', nf, 'odd s', nodd, bad, 'Y0 max ratio', worst)
