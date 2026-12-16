"""Per-edge maximum number of distinct values Q(v), T_E(v)=1, over ALL integral
(Q(M) in O, 2B(M,M) in O) binary O-lattices.  Exact clique search (see report)."""
import sys, math, itertools
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from fractions import Fraction as F
from rqf import QF
from indec import cf_list, convergents

def edges(D):
    _, _, s = cf_list(D, 2)
    cf, dl, s = cf_list(D, 4 * s + 16)
    cvs = convergents(cf, 4 * s + 13)
    al = [QF(D, 1, 0)] + [QF(D, p) + QF(D, q) * dl for (p, q) in cvs]
    out = []
    # alpha index k corresponds to cvs[k-1]; alpha_{i+2} = cf[i+1]*alpha_{i+1} + alpha_i ?
    for i in range(0, 2 * s, 2):
        nu, mu = al[i], al[i + 1]
        # find u with nu + u mu = al[i+2]
        d = al[i + 2] - nu
        u = d.a / mu.a if mu.a != 0 else d.b / mu.b
        assert u.denominator == 1 and mu * u == d, (D, i)
        out.append((nu, mu, int(u)))
    return out, s

def delta_of(nu, mu):
    # Tr(delta nu) = 1, Tr(delta mu) = 0
    D = nu.D
    A = [[2 * nu.a, 2 * nu.b * D], [2 * mu.a, 2 * mu.b * D]]
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return QF(D, A[1][1] / det, -A[1][0] / det)

def integral(x): return x.is_integral()

def adm_beta(a1, a2, nu, mu):
    """beta in (1/2)O with 2beta = c nu + n mu, c in {-1,0,1}, a1 a2 - beta^2 >> 0 or == 0."""
    D = nu.D
    p = a1 * a2
    out = []
    e = p.emb(); m = mu.emb(); v = nu.emb()
    for c in (-1, 0, 1):
        lo, hi = -10**9, 10**9
        for k in range(2):
            # |c v_k + n m_k| <= 2 sqrt(p_k)
            r = 2 * math.sqrt(max(e[k], 0)) + 1e-9
            a = (-r - c * v[k]) / m[k]; b = (r - c * v[k]) / m[k]
            if a > b: a, b = b, a
            lo, hi = max(lo, math.floor(a) - 1), min(hi, math.ceil(b) + 1)
        for n in range(lo, hi + 1):
            b2 = nu * c + mu * n
            be = b2 * F(1, 2)
            d = p - be * be
            if d.is_zero() or d.is_tot_pos():
                out.append(be)
    return out

def edge_max(D, nu, mu, u, want_examples=False):
    pts = [nu + mu * t for t in range(u + 1)]
    dl = delta_of(nu, mu)
    adm = {}
    def A(a, b):
        if (a, b) not in adm:
            adm[(a, b)] = adm_beta(pts[a], pts[b], nu, mu)
        return adm[(a, b)]
    best, bestex = min(1, len(pts)), None
    for a in range(u + 1):
        for b in range(a, u + 1):
            for be in A(a, b):
                G = [[pts[a], be], [be, pts[b]]]
                det = pts[a] * pts[b] - be * be
                if not det.is_tot_pos():
                    continue
                if a == b and be.b == 0 and be.a < 0: pass
                inv = det.inv()
                cands = []
                for t in range(u + 1):
                    for b1 in A(a, t):
                        for b2 in A(b, t):
                            x = (b1 * pts[b] - b2 * be) * inv
                            y = (b2 * pts[a] - b1 * be) * inv
                            if b1 * x + b2 * y == pts[t]:
                                cands.append((t, x, y))
                one, zero = QF(D, 1), QF(D, 0)
                cands.append((a, one, zero)); cands.append((b, zero, one))
                n = len(cands)
                def B(i, j):
                    t1, x1, y1 = cands[i]; t2, x2, y2 = cands[j]
                    return x1 * x2 * pts[a] + (x1 * y2 + x2 * y1) * be + y1 * y2 * pts[b]
                adj = [set() for _ in range(n)]
                for i in range(n):
                    for j in range(i + 1, n):
                        if integral(B(i, j) * 2):
                            adj[i].add(j); adj[j].add(i)
                # base e1,e2 are candidates with (x,y)=(1,0),(0,1): must be in clique
                i1 = [n - 2]
                i2 = [n - 1]
                assert i1 and i2
                pool = sorted(adj[i1[0]] & adj[i2[0]])
                # max distinct t over cliques in pool, plus {a,b}
                base_t = {a, b}
                res = clique_t(pool, adj, cands, base_t)
                if res[0] > best:
                    best, bestex = res[0], (a, b, be, [cands[i] for i in res[1]])
    return best, bestex, pts, dl

def clique_t(pool, adj, cands, base_t):
    best = [len(base_t), []]
    def rec(chosen, P, ts):
        rem = {cands[i][0] for i in P} - ts
        if len(ts) + len(rem) <= best[0]:
            return
        if len(ts) > best[0]:
            best[0], best[1] = len(ts), list(chosen)
        for k, i in enumerate(P):
            t = cands[i][0]
            newP = [j for j in P[k + 1:] if j in adj[i]]
            rec(chosen + [i], newP, ts | {t})
    rec([], pool, set(base_t))
    return best

if __name__ == '__main__':
    for D in [int(x) for x in sys.argv[1:]]:
        es, s = edges(D)
        row = []
        for (nu, mu, u) in es:
            bm, ex, pts, dl = edge_max(D, nu, mu, u)
            row.append((u, abs(mu.norm()), bm))
        print(D, 's=%d' % s, row, flush=True)
