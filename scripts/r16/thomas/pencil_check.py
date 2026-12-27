"""CERTIFIED check of Lemma K (pencil identity) on every maximal overlattice with an r_0 = 2 cone found from the rest pairs
(a in argv): N_0 = span of in-class differences (rank 2), A = q|N_0, H = r|N_0 (r = theta-coordinate), and for each
cone-0 target z: k = q(z, n_i), l = r(z, n_i); checks p(z, n_i) = 0 and the polynomial identity
 (k - x l)^T adj(A - xH) (k - x l) = det(A - xH) (m + (b-n) x - x^2) + f(x) (h x + l0),   h = det H,
with l0 an integer constant on each class."""
import sys
import numpy as np
import sympy as sp
from cap import pairlattice, rest_pairs, th, pari, cone_vectors
X = sp.symbols('x')
def forms(K, L, u, v):
    a = K.a
    b = sum(u[i]*v[j]*L.B[i][j] for i in range(len(u)) for j in range(len(v)))
    c0, c1, c2 = [int(t) for t in K.coords(b)]
    return (c0 + (c1 + a*c2)*a, -(c1 + a*c2), c2)   # (p, q, r) = (c, m, n) coordinates
nchk = 0
for a in map(int, sys.argv[1:]):
    K = th.Field(a); b = 2*a + 3; f = X*(X - a)*(X - b) - 1; seen = set()
    for r in rest_pairs(a):
        G, cb, L0 = pairlattice(K, a, r)
        for cbm, sk in th.maximal_overlattices(K, G, cb, limit=3000)[0]:
            L = th.lattice_from_cbasis(K, G, cbm)
            out, (P, Mq, Rr) = cone_vectors(K, L, 0)
            n = len(out)
            if n < 5: continue
            V = [np.array(o[2], dtype=object) for o in out]
            diffs = []
            for i in range(n):
                for j in range(i+1, n):
                    if P[i, j] != 0: diffs.append(V[i] - P[i, j]*V[j])
            Dm = pari.matrix(len(V[0]), len(diffs), [int(diffs[j][i]) for i in range(len(V[0])) for j in range(len(diffs))])
            Hn = pari.mathnf(Dm)
            if Hn.ncols() != 2: continue
            N = [np.array([int(Hn[i, j]) for i in range(len(V[0]))], dtype=object) for j in range(2)]
            A = sp.Matrix(2, 2, lambda i, j: forms(K, L, N[i], N[j])[1]); H = sp.Matrix(2, 2, lambda i, j: forms(K, L, N[i], N[j])[2])
            assert all(forms(K, L, N[i], N[j])[0] == 0 for i in range(2) for j in range(2))
            key = (a, tuple(A), tuple(H))
            if key in seen: continue
            seen.add(key)
            M = A - X*H; h = H.det(); l0s = {}
            for i, (m, nn, v) in enumerate(out):
                fz = [forms(K, L, V[i], N[t]) for t in range(2)]
                assert fz[0][0] == 0 and fz[1][0] == 0
                kk = sp.Matrix([fz[0][1], fz[1][1]]); ll = sp.Matrix([fz[0][2], fz[1][2]])
                kap = kk - X*ll
                lhs = sp.expand((kap.T*M.adjugate()*kap)[0])
                rem = sp.expand(lhs - M.det()*(m + (b - nn)*X - X**2))
                q, rr = sp.div(rem, sp.expand(f), X)
                assert rr == 0 and sp.Poly(q, X).degree() <= 1 and sp.Poly(q, X).coeff_monomial(X) == h, (q, rr)
                l0 = sp.Poly(q, X).coeff_monomial(1)
                cls = min(j for j in range(n) if j == i or P[i, j] != 0)
                l0s.setdefault(cls, set()).add(int(l0)); nchk += 1
            print('a', a, 'A', list(A), 'H', list(H), '#targets', n, 'l0 per class', {k: sorted(v) for k, v in l0s.items()}, flush=True)
            assert all(len(v) == 1 for v in l0s.values())
            Ls = [list(v)[0] for v in l0s.values()]
            sA = (A*H.adjugate()).trace(); dA = A.det(); DP = sA**2 - 4*h*dA; assert DP >= 0; x1 = (sA - sp.sqrt(DP))/(2*h); x2 = (sA + sp.sqrt(DP))/(2*h)
            for l0 in Ls: assert sp.simplify(l0 + h*x2) >= 0 and sp.simplify(-h*x1 - l0) >= 0          # Cor K1 window
            if len(Ls) == 2:                                                    # Cor K2
                assert Ls[0] + Ls[1] == -sA
                r2 = sA**2 - 4*h*dA - (2*Ls[0] + sA)**2
                assert r2 >= 0 and r2 % 4 == 0 and sp.sqrt(r2/4).is_integer, r2
                nK2 = globals().get('nK2', 0) + 1; globals()['nK2'] = nK2
print('identity checked for', nchk, 'targets: OK; Cor K1 window OK; Cor K2 checked on', globals().get('nK2',0), 'lattices')
