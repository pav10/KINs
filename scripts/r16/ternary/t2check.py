import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Check of Theorem T2 (Q-structure / Thue lemma) on concrete lattices.
For every edge carrying r T_E-orthonormal vectors (an r-frame) we compute: the frame shape Y_E, Gamma_E
(coordinates of alpha_E, mu_E in the basis 1, omega), the Q-structure V_E (row space in Q^{2r}), and check
   (a) Phi_V(v_E) = +-1  where Phi_V = primitive integral form prop. to det(xA + yA*) on V, v_E = (b_mu, -a_mu)
   (b) H_Y = +-Phi_V o Gamma_E^{-1}.
usage: python3 t2check.py X1+1 | X1+X2   (uses the D4 certificate field D = 1735874858046, a = 16)"""
import sys
sys.path.insert(0, _R+"/scripts/r15/rank")
from fieldrun import *
from lattice import lll_gram, enum_short, edge_deltas
import sympy as sp
from fractions import Fraction as Fr
x, y = sp.symbols('x y')

def coords(D, z):          # z = a + b sqrtD  ->  (p, q) with z = p + q*omega
    if D % 4 == 1:
        q = 2 * z.b; p = z.a - z.b; return Fr(p), Fr(q)
    return Fr(z.a), Fr(z.b)

def frames(D, G):
    r = len(G); basis = free_basis(D, r); n = 2 * r
    Bm = [[bform(G, basis[a], basis[b]) for b in range(n)] for a in range(n)]
    out = []
    for dl in edge_deltas(D):
        T = [[int((dl * Bm[a][b]).trace()) for b in range(n)] for a in range(n)]
        Tr, U = lll_gram(T)
        vs = []
        for nv, wv in enum_short(Tr, 1):
            if nv == 1: vs.append([sum(wv[i] * U[i][j] for i in range(n)) for j in range(n)])
        out.append((dl, vs))
    return out, basis

def kvec(D, basis, v, r):
    vec = [QF(D, 0, 0)] * r
    for a in range(len(v)):
        if v[a]: vec = [vec[k] + basis[a][k] * v[a] for k in range(r)]
    return vec

def kernel_mu(D, dl):
    # primitive mu in O with Tr(dl*mu) = 0 ; O = Z + Z omega
    w = omega(D); t1 = (dl).trace(); t2 = (dl * w).trace()
    g = sp.gcd(int(t1), int(t2)); p, q = int(t2) // g, -int(t1) // g
    return QF(D, p, 0) + QF(D, q, 0) * w

def run(D, G):
    r = len(G); fr, basis = frames(D, G); groups = []
    for idx, (dl, vs) in enumerate(fr):
        if len(vs) < r: continue
        assert len(vs) == r
        ev = [kvec(D, basis, v, r) for v in vs]
        Gm = [[bform(G, ev[a], ev[b]) for b in range(r)] for a in range(r)]
        mu = kernel_mu(D, dl)
        al = Gm[0][0]
        Y = [[None] * r for _ in range(r)]
        for a in range(r):
            for b in range(r):
                z = Gm[a][b] - (al if a == b else QF(D, 0, 0))
                # z = Y_ab * mu
                c = z.a / mu.a if mu.a != 0 else z.b / mu.b
                assert QF(D, c, 0) * mu == z; assert c.denominator == 1; Y[a][b] = int(c)
        aa, ba = coords(D, al); am, bm = coords(D, mu)
        Am = sp.Matrix(r, r, lambda a, b: sp.Rational(*coords(D, Gm[a][b])[0].as_integer_ratio()))
        As = sp.Matrix(r, r, lambda a, b: sp.Rational(*coords(D, Gm[a][b])[1].as_integer_ratio()))
        HY = sp.expand((x * sp.eye(r) + y * sp.Matrix(Y)).det())
        Vrow = sp.Matrix(vs).rref()[0]
        groups.append(dict(edge=idx, Y=Y, vals=len({str(Gm[a][a]) for a in range(r)}), V=Vrow, vs=sp.Matrix(vs),
                           A=Am, As=As, HY=HY, Gam=sp.Matrix([[aa, am], [ba, bm]]), vE=(bm, -am)))
    # group by Q-structure
    Vs = []
    for g in groups:
        for k, V in enumerate(Vs):
            if V == g['V']: g['grp'] = k; break
        else: Vs.append(g['V']); g['grp'] = len(Vs) - 1
    for k in range(len(Vs)):
        mem = [g for g in groups if g['grp'] == k]; g0 = mem[0]
        Phi = sp.expand((x * g0['A'] + y * g0['As']).det())
        Phi = sp.Poly(Phi, x, y); Phi = sp.Poly(sp.expand(Phi.as_expr() / Phi.content()), x, y)
        ok = True
        for g in mem:
            vE = g['vE']; val = Phi.as_expr().subs({x: vE[0], y: vE[1]})
            Gi = g['Gam'].inv(); pq = sp.Matrix([[x, y]]) * Gi
            comp = sp.expand(Phi.as_expr().subs({x: pq[0], y: pq[1]}, simultaneous=True))
            okb = sp.expand(comp - g['HY']) == 0 or sp.expand(comp + g['HY']) == 0
            ok &= abs(val) == 1 and okb
            print(f"  V{k} edge {g['edge']}: values {g['vals']} Y={g['Y']} Phi(v_E)={val} H_Y=+-Phi.Gam^-1: {okb}")
        print(f"V{k}: {len(mem)} edges, Phi = {sp.factor(Phi.as_expr())}, all checks {ok}")

if __name__ == "__main__":
    D, a, i1, m1, i2, m2 = 1735874858046, 16, 1, 4, 4, 7
    R = run_edge(D); al, mu = R['al'], R['mu']
    G1 = frameG(D, al, mu, a, i1, m1); G2 = frameG(D, al, mu, a, i2, m2)
    which = sys.argv[1] if len(sys.argv) > 1 else "X1+1"
    if which == "X1+1": run(D, diag_sum(G1, [[QF(D, 1, 0)]]))
    elif which == "X1+X2": run(D, diag_sum(G1, G2))
    elif which == "X1": run(D, G1)
