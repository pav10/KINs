"""Independent exact check (R1 code lattice.exact_sq_classes) of a unimodular quaternion-pair lattice.
M = Z^4, B(x,y) in O defined by Tr(d0 B) = x.y, Tr(d0 theta B) = x^T X y.  K-basis e_0, e_j."""
import sys, json
from unimod import *
from lattice import exact_sq_classes
from rqf import QF
def Bval(fld, i0, X, x, y):
    e0 = fld['edges'][i0]; t1, t2 = e0['t1'], e0['t2']
    n = sum(a*b for a, b in zip(x, y)); m = sum(x[i]*X[i][j]*y[j] for i in range(4) for j in range(4))
    return n*e0['al'] + F(m - n*t1, t2)*e0['mu']
def certify(D, A, B):
    fld, i0, lam = setup(D)
    X, ev = lattice(D, fld, i0, lam, A, B)
    E = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    Bm = [[Bval(fld, i0, X, E[i], E[j]) for j in range(4)] for i in range(4)]
    assert all(b.is_integral() for r in Bm for b in r)
    j = next(j for j in range(1, 4) if (Bm[0][0]*Bm[j][j]-Bm[0][j]*Bm[0][j]).norm() != 0)
    G = [[Bm[0][0], Bm[0][j]], [Bm[0][j], Bm[j][j]]]
    det = G[0][0]*G[1][1]-G[0][1]*G[0][1]
    basis = []
    for i in range(4):   # e_i = c1 e_0 + c2 e_j : solve G c = (B(e_0,e_i), B(e_j,e_i))
        r1, r2 = Bm[0][i], Bm[j][i]
        c1 = (r1*G[1][1]-r2*G[0][1])/det; c2 = (G[0][0]*r2-G[0][1]*r1)/det
        basis.append((c1, c2))
    # O-stability: theta e_i = sum X_ki e_k  (check in coordinates)
    th = fld['th']
    for i in range(4):
        for t in range(2):
            assert th*basis[i][t] == sum((QF(D, X[k][i], 0)*basis[k][t] for k in range(4)), QF(D, 0, 0))
    # unimodular: Gram det of (M, T_{d0}) is 1 by construction (T = I)
    cl, pe = exact_sq_classes(D, G, basis)
    return len(cl), pe, [str(c) for c in cl], str(det), det.norm()
if __name__ == '__main__':
    for D, A, B in [(24701, (0,1,4), (-6,-29,24)), (35113, (0,1,6), (-24,-7,18)), (44581, (0,3,10), (-12,-11,12)), (58145, (0,8,9), (-8,-16,9)), (130,None,None)]:
        if A is None:
            r = run(D); A, B = r['wit']['A'], r['wit']['B']
        print(D, A, B, certify(D, A, B), flush=True)
