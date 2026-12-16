"""X-model (proved equivalence, see report): a Q-integral binary O-lattice M with edge functional
delta  <->  (M, b = Tr(delta 2B)) even Z-lattice of rank 4 + W = mult. by omega, b-self-adjoint,
W^2 = tW + n, and b(mu x, y) = 0 mod Q_E for all x, y (mu = intermediate convergent of E).
Search: fixed Gram A (basis e_j), find W via X = 2W - t (similarity of ratio sqrt D):
columns x_j = X e_j in M, b(x_i, x_j) = D A_ij, b(x_i, e_j) = b(e_i, x_j), x_j = -t e_j mod 2M.
Then build the O-lattice and evaluate EXACTLY all edges (edge_roots) -> values, classes."""
import sys, itertools, math
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src')); sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from fractions import Fraction as F
from rqf import QF
from lattice import enum_short, lll_gram, edge_deltas
from nc_complete import edge_roots, classes_of

def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def bil(A, x, y):
    return sum(x[i] * A[i][j] * y[j] for i in range(4) for j in range(4))

def short_vectors_norm(A, N):
    """all v (both signs) with v^T A v == N."""
    out = []
    for nv, v in enum_short(A, N):
        if nv == N:
            out.append(v); out.append(tuple(-x for x in v))
    return out

def similarities(A, D):
    """all integer X (columns x_j) with X^T A X = D A, A X symmetric (b-self-adjoint),
    X = -t I mod 2 where t = D % 4 == 1 (so W = (X + t)/2 integral), trace X = 0 for t=0 / ..."""
    t = 1 if D % 4 == 1 else 0
    cache = {}
    cand = []
    for j in range(4):
        N = D * A[j][j]
        if N not in cache:
            cache[N] = short_vectors_norm(A, N)
        cand.append([x for x in cache[N] if (not t) or all((x[i] + (i == j)) % 2 == 0 for i in range(4))])
    sols = []
    def rec(j, cols):
        if j == 4:
            sols.append([list(r) for r in zip(*cols)])   # matrix with columns cols
            return
        for x in cand[j]:
            ok = True
            for i in range(j):
                if bil(A, cols[i], x) != D * A[i][j]: ok = False; break
                # self-adjoint: b(X e_i, e_j) = b(e_i, X e_j)
                if sum(cols[i][k] * A[k][j] for k in range(4)) != sum(A[i][k] * x[k] for k in range(4)): ok = False; break
            if ok and sum(x[k] * A[k][j] for k in range(4)) != sum(A[j][k] * x[k] for k in range(4)):
                ok = False
            if ok:
                rec(j + 1, cols + [x])
    rec(0, [])
    # X^2 = D needs also the minimal polynomial: X^T A X = D A and A X = X^T A  =>  A X^2 = D A  => X^2 = D.
    return sols

def build_lattice(D, A, Xm, dlt):
    """O-lattice from (A, X): returns (G, basis) as used by edge_roots: G Gram (Q-form B) on a
    K^2 frame, basis = Z-basis of M as K^2 vectors."""
    t = 1 if D % 4 == 1 else 0
    W = [[F(Xm[i][j] + t * (i == j), 2) if t else F(Xm[i][j]) for j in range(4)] for i in range(4)]
    om = QF(D, F(1, 2), F(1, 2)) if t else QF(D, 0, 1)
    def Wv(v): return [sum(W[i][j] * v[j] for j in range(4)) for i in range(4)]
    E = [[int(i == j) for j in range(4)] for i in range(4)]
    # pick v1 = e_0, v2 = first e_k making {v1, Wv1, v2, Wv2} a Q-basis
    def det4(M):
        from itertools import permutations
        s = 0
        for p in permutations(range(4)):
            sg = 1
            for i in range(4):
                for j in range(i + 1, 4):
                    if p[i] > p[j]: sg = -sg
            pr = 1
            for i in range(4): pr *= M[i][p[i]]
            s += sg * pr
        return s
    v1 = E[0]
    for k in range(1, 4):
        Bm = [v1, Wv(v1), E[k], Wv(E[k])]
        if det4([[F(x) for x in r] for r in Bm]) != 0:
            v2 = E[k]; break
    # coordinates of e_j in Q-basis (v1, W v1, v2, W v2): solve
    Bcols = [v1, Wv(v1), v2, Wv(v2)]
    # matrix with these as columns: P c = e_j
    P = [[F(Bcols[c][r]) for c in range(4)] for r in range(4)]
    def solve(P, b):
        n = 4; M = [P[i][:] + [F(b[i])] for i in range(n)]
        for c in range(n):
            piv = next(r for r in range(c, n) if M[r][c] != 0)
            M[c], M[piv] = M[piv], M[c]
            for r in range(n):
                if r != c and M[r][c] != 0:
                    f = M[r][c] / M[c][c]
                    M[r] = [M[r][k] - f * M[c][k] for k in range(n + 1)]
        return [M[i][n] / M[i][i] for i in range(n)]
    basis = []
    for j in range(4):
        c = solve(P, E[j])
        basis.append((QF(D, c[0]) + om * c[1], QF(D, c[2]) + om * c[3]))
    # K-valued 2B(x, y): Tr(dlt*y2B) = b(x,y), Tr(dlt*om*y2B) = b(Wx, y)
    def twoB(x, y):
        b0 = bil(A, x, y); b1 = sum(Wv(x)[i] * A[i][j] * y[j] for i in range(4) for j in range(4))
        # unknown z = z0 + z1 sqrtD : Tr(dlt z) = 2(dlt.a z0 + dlt.b z1 D), Tr(dlt om z)
        do = dlt * om
        M2 = [[2 * dlt.a, 2 * dlt.b * D], [2 * do.a, 2 * do.b * D]]
        dt = M2[0][0] * M2[1][1] - M2[0][1] * M2[1][0]
        z0 = (b0 * M2[1][1] - b1 * M2[0][1]) / dt
        z1 = (M2[0][0] * b1 - M2[1][0] * b0) / dt
        return QF(D, z0, z1)
    vv = [v1, v2]
    G = [[twoB(vv[i], vv[j]) * F(1, 2) for j in range(2)] for i in range(2)]
    return G, basis

def certify(D, A, Xm, dlt):
    G, basis = build_lattice(D, A, Xm, dlt)
    two = QF(D, 2)
    G2 = [[G[i][j] * two for j in range(2)] for i in range(2)]
    from lattice import Bform
    for x in basis:
        assert Bform(G, x, x).is_integral()
        for y in basis:
            assert Bform(G2, x, y).is_integral()
    er = edge_roots(D, G, G2, basis)
    allv = [v for vals, _ in er for v in vals]
    return er, classes_of(allv), G, basis
