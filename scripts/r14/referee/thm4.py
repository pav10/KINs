"""Referee test of Theorem 4 (frame lattices) and Proposition 8 (det, J)."""
from math import isqrt
from fractions import Fraction as Fr
from qa import *

def Xs(a):
    out = []
    for i in range(0, a+1):
        m2 = 1 + i*(a-i)
        m = isqrt(m2)
        if m*m == m2:
            for mm in {m, -m}:
                out.append([[i, mm], [mm, a-i]])
    return out

def gram_transform(K, G, C):
    # C integer 2x2, columns new basis; returns C^T G C
    out = [[None]*2 for _ in range(2)]
    for p in range(2):
        for q in range(2):
            s = (0, 0)
            for u_ in range(2):
                for v in range(2):
                    s = K.add(s, K.sc(C[u_][p]*C[v][q], G[u_][v]))
            out[p][q] = s
    return out

def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]

stats = dict(cases=0, posfail=0, stepfail=0, detfail=0, Jfail=0, uni=0, uni_det_eps=0, ptfail=0, flankfail_pos=0, flank_cases=0)
for a in range(1, 13):
    XL = Xs(a)
    for U in list(range(a+1, a+5)) + list(range(max(1, a-2), a+1)):
        for r in range(1, 5):
            P = [U] + [a]*(2*r+1) + [U]; n = len(P)
            h = matP(P)[0][0]; t0 = t0_of(P)
            ts = [t0 + k*h for k in range(3) if t0 + k*h >= 1]
            tU_num = h - 2*U + a; tU_den = U*U - a*U - 1
            if tU_den > 0 and tU_num > 0 and tU_num % tU_den == 0: ts.append(tU_num//tU_den)
            for t in ts:
                try: K, (h, g, _, h2) = field_of(P, t)
                except AssertionError: continue
                B = betas(K, P, n+3)
                al = lambda j: B[2*j-1]; mu = lambda j: B[2*j]
                eps = B[n]
                for X in XL:
                    G = [[K.add(al(1), K.sc(X[0][0], mu(1))), K.sc(X[0][1], mu(1))],
                         [K.sc(X[1][0], mu(1)), K.add(al(1), K.sc(X[1][1], mu(1)))]]
                    det = K.add(K.mul(G[0][0], G[1][1]), K.sc(-1, K.mul(G[0][1], G[1][0])))
                    pos = K.tp(G[0][0]) and K.tp(det)
                    if U <= a:
                        stats['flank_cases'] += 1
                        if not pos: stats['flankfail_pos'] += 1
                        continue
                    stats['cases'] += 1
                    if not pos: stats['posfail'] += 1
                    # det formula
                    y2 = (K.n0, K.t)
                    dform = K.add(K.add(K.sc(U*U-a*U-1, y2), (0, 2*U-a)), (1, 0))
                    if det != dform: stats['detfail'] += 1
                    Jn = (U*U-a*U-1)*t + 2*U - a
                    if Jn % h or K.norm(det) != (Jn//h)**2: stats['Jfail'] += 1
                    if Jn == h:
                        stats['uni'] += 1
                        if det == eps: stats['uni_det_eps'] += 1
                    # step: basis X^{j-1}
                    Xinv = [[X[1][1]*-1, X[0][1]], [X[1][0], -X[0][0]]]   # inverse of det -1 matrix: -adj
                    Xinv = [[-X[1][1], X[0][1]], [X[1][0], -X[0][0]]]
                    assert mm(X, Xinv) == [[1, 0], [0, 1]]
                    for j in range(0, r+2):
                        C = Xinv if j == 0 else [[1, 0], [0, 1]]
                        for _ in range(j-1): C = mm(C, X)
                        Gj = gram_transform(K, G, C)
                        Aj = al(j) if j >= 1 else K.add(al(0), K.sc(U-a, mu(0)))
                        exp = [[K.add(Aj, K.sc(X[0][0], mu(j))), K.sc(X[0][1], mu(j))],
                               [K.sc(X[0][1], mu(j)), K.add(Aj, K.sc(X[1][1], mu(j)))]]
                        if Gj != exp: stats['stepfail'] += 1
                        # sail positions
                        uj = P[2*j]
                        off = (U - a) if j == 0 else 0
                        for q in (X[0][0] + off, X[1][1] + off):
                            if not (0 <= q <= uj): stats['ptfail'] += 1
                            if 1 <= X[0][0] <= a-1 and not (1 <= q <= uj-1): stats['ptfail'] += 1
print(stats)
