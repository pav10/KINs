import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Certificate for the s = 4 family (rank r = len(v)):
   q = |v|^2 (q = 2 mod 4, v primitive, v_i^2 distinct > 0), k even >= 2, c = kq+1, a = k + q(k^2+kq+1)/2,
   D = a^2 + c, mu = a + sqrt D, mu' = a - sqrt D, G = I + mu v v^T, N = O^r + O v/mu'.
Checks: D squarefree (sympy), CF sqrt D = [a; k+q, q, k+q, 2a], N classical & unimodular & tp,
complete class count (tern.classes: exact per-edge enumeration) = 4r, and the 4r explicit vectors
e_i, f_i = e_i + v_i (beta/eps) v/mu', g_i = mu e_i + k v_i v/mu', h_i = mu' e_i - v_i (mu/eps) v/mu'
with values x_t, sigma(x_t), y_t, sigma(y_t) (t = v_i^2).
Usage: python3 cert4.py q "(v1,..,vr)" k [k ...]"""
import sys, os
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
from en3 import coords, hnf_rows, lcm
sys.path.insert(0, (_R + '/src')); sys.path.insert(0, (_R + '/scripts/r15/rank'))
from fractions import Fraction as F
from rqf import QF, same_square_class, fundamental_unit
from indec import cf_list
from tern import classes, bform
from lattice import edge_deltas
from sympy import factorint

def det(M):
    n = len(M)
    if n == 1: return M[0][0]
    s = None
    for j in range(n):
        minor = [row[:j] + row[j+1:] for row in M[1:]]
        t = M[0][j] * det(minor)
        t = t if j % 2 == 0 else -t
        s = t if s is None else s + t
    return s

def cert(q, v, k):
    r = len(v); assert sum(x*x for x in v) == q and q % 4 == 2 and k % 2 == 0 and k >= 2
    c = k*q + 1; assert (q*(k*k + k*q + 1)) % 2 == 0
    a = k + q*(k*k + k*q + 1)//2; D = a*a + c
    import cypari2; pari = cypari2.Pari(); from math import gcd
    Pk, Rk = k*k + q*k + 1, D // (k*k + q*k + 1); assert Pk*Rk == D
    assert gcd(Pk, Rk) == 1 and pari.issquarefree(Pk) and pari.issquarefree(Rk), "D not squarefree"
    fac = {Pk: 1, Rk: 1} if D > 10**30 else factorint(D)
    assert D % 4 in (2, 3)
    cf, _, s = cf_list(D, 6); assert s == 4 and cf[:5] == [a, k+q, q, k+q, 2*a], (s, cf[:6])
    z, one = QF(D, 0, 0), QF(D, 1, 0); w = QF(D, 0, 1)
    mu, mup = QF(D, a, 1), QF(D, a, -1)
    eps, _ = fundamental_unit(D); beta = one + mu*(k+q)
    assert eps == beta + (q*beta + mu)*(k+q)               # far vertex of E1
    assert eps*mup*mup == one + mu*q                        # x_q = eps mu'^2
    G = [[(one if i == j else z) + mu*(v[i]*v[j]) for j in range(r)] for i in range(r)]
    E = lambda i: [one if j == i else z for j in range(r)]
    vm = [mup.inv()*x for x in v]                           # v/mu'
    gens = [E(i) for i in range(r)] + [[w*x for x in E(i)] for i in range(r)] + [vm, [w*x for x in vm]]
    rows = []
    for g in gens:
        rr = []
        for x in g: rr += list(coords(D, x))
        rows.append(rr)
    den = 1
    for rr in rows:
        for x in rr: den = lcm(den, x.denominator)
    H = hnf_rows([[int(x*den) for x in rr] for rr in rows]); assert len(H) == 2*r
    basis = [tuple(QF(D, F(h[2*j], den), 0) + w*F(h[2*j+1], den) for j in range(r)) for h in H]
    # classical + unimodular: B(b_i,b_j) in O; det of the trace form = Delta^r
    Bm = [[bform(G, x, y) for y in basis] for x in basis]
    assert all(b.is_integral() for row in Bm for b in row), "not classical"
    T = [[int((b).trace()) for b in row] for row in Bm]
    Delta = 4*D
    assert det(T) == Delta**r, "not unimodular"
    # tp definite: leading minors of G totally positive
    for m in range(1, r+1):
        dm = det([row[:m] for row in G[:m]]); assert dm.is_tot_pos()
    # explicit vectors
    def inN(x):
        rr = []
        for t in x: rr += list(coords(D, t))
        # solve rr = sum y_i H_i/den (upper-triangular HNF)
        y = [F(0)]*(2*r); res = [F(t)*den for t in rr]
        for i in range(2*r):
            piv = next(j for j in range(2*r) if H[i][j])
            y[i] = res[piv] / H[i][piv]
            res = [res[j] - y[i]*H[i][j] for j in range(2*r)]
        return all(t.denominator == 1 for t in y) and all(t == 0 for t in res)
    pred = []
    for i in range(r):
        t = v[i]**2
        e_i = E(i)
        f_i = [e_i[j] + (beta/eps)*v[i]*vm[j] for j in range(r)]
        g_i = [mu*e_i[j] + vm[j]*(k*v[i]) for j in range(r)]
        h_i = [mup*e_i[j] - (mu/eps)*v[i]*vm[j] for j in range(r)]
        xt = one + mu*t; yt = beta + (q*beta + mu)*(k + t)
        for vec, val in ((e_i, xt), (f_i, xt.conj()), (g_i, yt), (h_i, yt.conj())):
            assert inN(vec) and bform(G, vec, vec) == val, (i, val)
            pred.append(val)
    for x in range(len(pred)):
        for y in range(x):
            assert not same_square_class(pred[x], pred[y])
    cl, per = classes(D, G, basis=basis)
    print("q", q, "v", v, "k", k, "D", D, "=", "*".join(map(str, sorted(fac))), "s", s, "classes", len(cl),
          "per edge", [len(p) for p in per], "explicit 4r distinct: OK", flush=True)
    assert len(cl) == 4*r
    return D

if __name__ == "__main__":
    q = int(sys.argv[1]); v = eval(sys.argv[2])
    for kk in sys.argv[3:]:
        try: cert(q, v, int(kk))
        except AssertionError as ex: print("k", kk, "FAIL", ex, flush=True)
