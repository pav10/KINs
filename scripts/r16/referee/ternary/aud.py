import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Referee check of T3 L3.1 (via B1), Thm 2.1, Cor 3.3 on explicit lattices.  Repo src code only (QF, edge_deltas,
exact LLL + Fincke-Pohst); no author code except field data (run edge) via fieldrun."""
import sys
sys.path.insert(0, _R+"/src"); sys.path.insert(0, _R+"/scripts/r15/rank")
from fractions import Fraction as F
from math import gcd
from rqf import QF
from lattice import edge_deltas, enum_short_reduced
import sympy as sp
X, Yv = sp.symbols('x y')

def om(D): return QF(D, F(1,2), F(1,2)) if D % 4 == 1 else QF(D, 0, 1)
def co(D, z):  # z = p + q*omega
    if D % 4 == 1: return (z.a - z.b, 2*z.b)
    return (z.a, z.b)
def bf(G, v, w):
    D = G[0][0].D; s = QF(D,0,0)
    for a in range(len(G)):
        for b in range(len(G)): s = s + v[a]*G[a][b]*w[b]
    return s
def basis(D, r):
    o, z, w = QF(D,1,0), QF(D,0,0), om(D)
    return [tuple(c if j == k else z for j in range(r)) for c in (o, w) for k in range(r)]
def comb(D, B, v):
    r = len(B[0]); out = [QF(D,0,0)]*r
    for i, c in enumerate(v):
        if c: out = [out[k] + B[i][k]*QF(D,c,0) for k in range(r)]
    return out

def analyse(D, G, label):
    r = len(G); B = basis(D, r); n = 2*r; w = om(D)
    Bm = [[bf(G, B[a], B[b]) for b in range(n)] for a in range(n)]
    res = []
    for idx, dl in enumerate(edge_deltas(D)):
        T = [[int((dl*Bm[a][b]).trace()) for b in range(n)] for a in range(n)]
        t1, t2 = int(dl.trace()), int((dl*w).trace()); g = gcd(t1, t2)
        mu = QF(D, t2//g, 0) + QF(D, -t1//g, 0)*w; Q = abs(mu.norm())
        vs = [v for nv, v in enum_short_reduced(T, 1)]
        vals = {str(bf(G, comb(D,B,v), comb(D,B,v))) for v in vs}
        rec = dict(edge=idx, Q=Q, k=len(vs), nvals=len(vals), vE=(t1, t2))
        if len(vs) == r:
            # B1: complement of U in (M,T) has T-values in QZ
            Mp = []
            for i in range(n):
                e = [int(i == j) for j in range(n)]
                c = [sum(e[a]*T[a][b]*u[b] for a in range(n) for b in range(n)) for u in vs]
                Mp.append([e[j] - sum(c[k]*vs[k][j] for k in range(r)) for j in range(n)])
            ok = all(sum(x[a]*T[a][b]*y[b] for a in range(n) for b in range(n)) % Q == 0 for x in Mp for y in Mp)
            rec['B1'] = ok and Q > 1
            ev = [comb(D, B, v) for v in vs]
            Gm = [[bf(G, ev[a], ev[b]) for b in range(r)] for a in range(r)]
            A = sp.Matrix(r, r, lambda a, b: sp.Rational(co(D, Gm[a][b])[0]))
            As = sp.Matrix(r, r, lambda a, b: sp.Rational(co(D, Gm[a][b])[1]))
            P = sp.Poly(sp.expand((X*A + Yv*As).det()), X, Yv)
            P = sp.Poly(sp.expand(P.as_expr()/P.content()), X, Yv)
            rec['Phi_vE'] = P.as_expr().subs({X: t1, Yv: t2})
            rec['V'] = sp.Matrix(vs).rref()[0]; rec['U'] = vs; rec['Phi'] = sp.factor(P.as_expr())
            rec['T'] = T
        res.append(rec)
    # Cor 3.3 test: for frame edges E,E': if T_E(e') < Q_E for all frame vectors e' of E' then e' in U_E
    fr = [x for x in res if 'U' in x]
    for x in fr:
        for y in fr:
            if x is y: continue
            T = x['T']; n = len(T)
            tv = [sum(e[a]*T[a][b]*e[b] for a in range(n) for b in range(n)) for e in y['U']]
            Ux = sp.Matrix(x['U'])
            def inspan(e):
                try:
                    sol, par = Ux.T.gauss_jordan_solve(sp.Matrix(list(e)))
                except ValueError:
                    return False
                return all(t.is_integer for t in sol)
            inU = all(inspan(e) for e in y['U'])
            sameV = x['V'] == y['V']
            pred = max(tv) < x['Q']
            print(f"  [{label}] E{x['edge']}->E{y['edge']}: max T_E(e')={max(tv)} Q_E={x['Q']} pred_subset={pred} U'<=U:{inU} sameQstr:{sameV}")
            if pred: assert inU
    for x in res:
        print(f"  [{label}] " + str({k: x[k] for k in ('edge','Q','k','nvals','B1','Phi_vE','Phi') if k in x}))

if __name__ == "__main__":
    from fieldrun import run_edge, frameG, diag_sum
    D, a, i, m = map(int, sys.argv[1:5]); extra = sys.argv[5] if len(sys.argv) > 5 else "1"
    R = run_edge(D); G1 = frameG(D, R['al'], R['mu'], a, i, m)
    print("s =", R['s'], "cf", R['cf'])
    if extra == "1": G = diag_sum(G1, [[QF(D,1,0)]])
    elif extra == "bin": G = G1
    elif extra == "diag":   # <al> + <al+mu> + <al+2mu> on run edge
        al, mu = R['al'], R['mu']; z = QF(D,0,0)
        G = [[al, z, z], [z, al+mu, z], [z, z, al+QF(D,2,0)*mu]]
    analyse(D, G, extra)
