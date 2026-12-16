"""For pp points (height>1) of selected fields: m(x) vs fmin(x) = min over facet reps G and TP units u
of Tr(delta'_G u x)  (= min over all facet functionals in a unit window |e_i|<=B)."""
import sys, json, itertools
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..')); sys.path.insert(0, __import__('os').environ.get('SAILS_PATH', __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', '..', 'sails')))
import r7_cubic as R
from sails.sail import parallelepiped, pp_point
from sails.compute import compute_field
from sails import exact
R.pari.allocatemem(2*10**9)

def mm(A, B):
    n = len(A); return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)) for i in range(n))
def mpow(K, i, e):
    n = K.n; M = tuple(tuple(int(i2 == j) for j in range(n)) for i2 in range(n))
    base = K.U[i] if e >= 0 else K.Uinv[i]
    for _ in range(abs(e)): M = mm(base, M)
    return M

def run(coeffs, B):
    res = compute_field(coeffs, tp_only=True); K = res.K; O = R.Order(K.pol, K.zk)
    facets = list(res.orthants[0].facets.values())
    rmax = max(F.d for F in facets)
    units = []
    for es in itertools.product(range(-B, B+1), repeat=K.n-1):
        M = None
        for i, e in enumerate(es):
            P = mpow(K, i, e); M = P if M is None else mm(P, M)
        units.append((es, M))
    # functionals c_G composed with unit matrices: row vectors c_G * M
    funcs = [(F.d, tuple(sum(F.c[k]*M[k][j] for k in range(K.n)) for j in range(K.n)), es) for F in facets for es, M in units]
    out = []
    for F in facets:
        for simplex in F.fine:
            M, Rr, ad = parallelepiped(simplex)
            for r in Rr:
                if int(sum(r)) == 0: continue
                x = pp_point(M, r, ad)
                L = sum(int(a)*int(b) for a, b in zip(F.c, x))
                m, _ = O.min_trace(O.elt(x))
                best = min((sum(int(a)*int(b) for a, b in zip(c, x)), d, es) for d, c, es in funcs)
                out.append(dict(rF=F.d, L=L, m=m, fmin=best[0], rG=best[1], es=best[2]))
    return dict(coeffs=coeffs, rmax=rmax, pts=out)

if __name__ == "__main__":
    B = int(sys.argv[1])
    for line in sys.stdin:
        d = json.loads(line)
        r = run(d["coeffs"], B); r["label"] = d["label"]; print(json.dumps(r), flush=True)
