"""Complete s_sq(M) for a free binary O-lattice, O = Z[y] = O_K, via the T_E forms on all s edges mod (O^x)^2.
Own Fincke-Pohst (exact Fractions) after PARI LLL (qflllgram) preconditioning."""
from fractions import Fraction as Fr
from math import isqrt, floor, ceil
import cypari2
from qa import *
pari = cypari2.Pari()

def zbasis_gram_T(K, G, mu):
    m0, m1 = mu
    ys = [(1, 0), (0, 1)]
    basis = [(0, ys[0]), (0, ys[1]), (1, ys[0]), (1, ys[1])]   # (coord index, multiplier)
    T = [[0]*4 for _ in range(4)]
    for p, (i, yi) in enumerate(basis):
        for q, (j, yj) in enumerate(basis):
            b = K.mul(K.mul(yi, yj), G[i][j])
            T[p][q] = m1*b[0] - m0*b[1]
    return T

def fp_norm1(T):
    """all integer v != 0 with v^T T v == 1 (T integral pos def 4x4)"""
    n = len(T)
    M = pari.matrix(n, n, [T[i][j] for i in range(n) for j in range(n)])
    U = pari.qflllgram(M)
    Ui = [[int(U[i][j]) for j in range(n)] for i in range(n)]   # pari: U[i][j]? check below
    # pari matrices are indexed M[row, col] via M[i,j]; cypari2 M[i][j] = column? use explicit
    Ui = [[int(U[i, j]) for j in range(n)] for i in range(n)]
    R = [[sum(Ui[a][i]*T[a][b]*Ui[b][j] for a in range(n) for b in range(n)) for j in range(n)] for i in range(n)]
    # Cholesky-like decomposition q_ij (Fincke-Pohst)
    q = [[Fr(R[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            q[j][i] = q[i][j]; q[i][j] = q[i][j]/q[i][i]
        for k in range(i+1, n):
            for l in range(k, n):
                q[k][l] -= q[k][i]*q[i][l]
    sols = []
    x = [0]*n
    def rec(i, rem):
        # rem = remaining budget
        c = -sum(q[i][j]*x[j] for j in range(i+1, n))
        rad2 = rem / q[i][i]
        lo = ceil(c - Fr(isqrt(int(rad2) + 1) + 1)); hi = floor(c + isqrt(int(rad2) + 1) + 1)
        for xi in range(lo, hi+1):
            val = q[i][i]*(xi - c)**2
            if val <= rem:
                x[i] = xi
                if i == 0:
                    if rem - val == 0 and any(x): sols.append(list(x))
                else:
                    rec(i-1, rem - val)
        x[i] = 0
    rec(n-1, Fr(1))
    out = []
    for z in sols:
        v = [sum(Ui[i][j]*z[j] for j in range(n)) for i in range(n)]
        assert sum(v[a]*T[a][b]*v[b] for a in range(n) for b in range(n)) == 1
        out.append(v)
    return out

def Qval(K, G, v):
    w = [(v[0], v[1]), (v[2], v[3])]
    s = (0, 0)
    for i in range(2):
        for j in range(2):
            s = K.add(s, K.mul(K.mul(w[i], w[j]), G[i][j]))
    return s

def classes(K, vals, d):
    reps = []
    for x in vals:
        for R in reps:
            if is_K_square(K, K.mul(x, R[0]), d):
                R.append(x); break
        else:
            reps.append([x])
    return reps

def s_sq(K, P, G, d):
    """edges E_j, eps E_j, j = 0..(n-1)/2 (s edges mod (O^x)^2 when N(eps)=+1). Returns (#classes, per-edge counts, vals)"""
    n = len(P); m = (n-1)//2
    B = betas(K, P, n+3); eps = B[n]
    allv = []; per = []
    for e in (0, 1):
        for j in range(m+1):
            mu = B[2*j]; al = B[2*j-1]
            if e: mu = K.mul(eps, mu); al = K.mul(eps, al)
            T = zbasis_gram_T(K, G, mu)
            vs = fp_norm1(T)
            vals = set()
            for v in vs:
                x = Qval(K, G, v)
                assert K.tp(x)
                # on edge: x = al + q mu
                dx = (x[0]-al[0], x[1]-al[1])
                # solve dx = q*mu
                qq = Fr(dx[1], mu[1]) if mu[1] else Fr(dx[0], mu[0])
                assert qq.denominator == 1 and K.sc(int(qq), mu) == dx and 0 <= qq <= P[2*j], (x, qq)
                vals.add(x)
            per.append(len(vals)); allv += list(vals)
    allv = list(set(allv))
    return len(classes(K, allv, d)), per, allv
