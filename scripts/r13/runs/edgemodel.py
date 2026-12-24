import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""General edge model (any s): all classical binary lattices M having two T_E-orthonormal vectors on some
edge E  <->  (E, X in Sym_2(Z), C)  with  P = P0 C^{-1},  G0 = C^{-T} H(X) C^{-1} integral,  C t2 X C^{-1} integral.
M has Z-basis (v1,v2,p1,p2), T_E = I_2 + Q G0, mu acts by Mmu = [[N, Q H C^-1],[C, Z]].
All other edges evaluated by T_{E'} = a T + b T Mmu.   S2(K) = max s_sq over these lattices."""
import sys, json, time
sys.path.insert(0, _os.path.join(_ROOT, "src"))
from fractions import Fraction as F
from math import isqrt
from rqf import QF, fundamental_unit, same_square_class
from indec import cf_list, convergents, normalize_unit
from lattice import enum_short_reduced, _balance
from complete import _sqfree_part

def field(D):
    _, _, s = cf_list(D, 2)
    cf, dl, s = cf_list(D, 4*s+16)
    cvs = convergents(cf, 4*s+13)
    al = [QF(D,1,0)] + [QF(D,p,0)+QF(D,q,0)*dl for (p,q) in cvs]
    edges = []
    eps, Ne = fundamental_unit(D); usq = eps*eps
    th = QF(D, F(1,2), F(1,2)) if D % 4 == 1 else QF(D, 0, 1)
    for i in range(0, 2*s, 2):
        a0, mu, a2 = al[i], al[i+1], al[i+2]
        # u with a2 = a0 + u mu
        d = a2 - a0
        u = d.a/mu.a if mu.a != 0 else d.b/mu.b
        assert u.denominator == 1 and a0 + QF(D,u,0)*mu == a2
        A = [[2*a0.a, 2*a0.b*D],[2*mu.a, 2*mu.b*D]]
        det = A[0][0]*A[1][1]-A[0][1]*A[1][0]
        dlt = QF(D, A[1][1]/det, -A[1][0]/det)
        assert (dlt*a0).trace() == 1 and (dlt*mu).trace() == 0 and dlt.is_tot_pos()
        Q = -mu.norm(); assert Q > 0 and Q.denominator == 1
        db = _balance(dlt, usq); fac = dlt/db
        a0, mu, dlt = a0*fac, mu*fac, db
        assert (dlt*a0).trace() == 1 and (dlt*mu).trace() == 0 and a0.is_tot_pos() and a0.is_integral()
        edges.append(dict(i=i, al=a0, mu=mu, u=int(u), dlt=dlt, Q=int(Q), tau=int(th.trace()), nth=int(th.norm()),
                          t1=int((dlt*th*a0).trace()), t2=int((dlt*th*mu).trace())))
    eps, Ne = fundamental_unit(D)
    return dict(D=D, s=s, edges=edges, eps=eps, Ne=Ne, th=th)

def coords(x, al, mu):
    """x = y0*al + y1*mu (rationals)."""
    det = al.a*mu.b - al.b*mu.a
    return (x.a*mu.b - x.b*mu.a)/det, (al.a*x.b - al.b*x.a)/det

def X_iter(e):
    al, mu, u = e['al'], e['mu'], e['u']
    D = al.D
    for x1 in range(u+1):
        for x2 in range(x1, u+1):
            p = (al+x1*mu)*(al+x2*mu)
            a = 0
            while True:
                if not (p - a*a*mu*mu).is_tot_pos(): break
                yield x1, x2, a
                a += 1

def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def lattices(e):
    """yield (X, C, G0, T (4x4), Mmu (4x4))"""
    Q, tau, t1, t2, nth = e['Q'], e['tau'], e['t1'], e['t2'], e['nth']
    for x1, x2, a in X_iter(e):
        X = [[x1,a],[a,x2]]
        N = [[t1*(i==j)+t2*X[i][j] for j in range(2)] for i in range(2)]
        N2 = mm(N,N)
        QH = [[tau*N[i][j]-nth*(i==j)-N2[i][j] for j in range(2)] for i in range(2)]
        assert all(QH[i][j] % Q == 0 for i in range(2) for j in range(2))
        H = [[QH[i][j]//Q for j in range(2)] for i in range(2)]
        dH = H[0][0]*H[1][1]-H[0][1]**2
        assert dH > 0 and H[0][0] > 0
        c = 1
        while c*c <= dH:
            if dH % (c*c) == 0:
                for ca in range(1, c+1):
                    if c % ca: continue
                    cd = c//ca
                    for cb in range(cd):
                        # C = [[ca,cb],[0,cd]], C^-1 = [[cd,-cb],[0,ca]]/c
                        Ci = [[cd,-cb],[0,ca]]
                        C = [[ca,cb],[0,cd]]
                        HC = mm(H, Ci)                      # H C^-1 * c
                        G0n = mm([[Ci[0][0],Ci[1][0]],[Ci[0][1],Ci[1][1]]], HC)   # *c^2
                        if any(G0n[i][j] % (c*c) for i in range(2) for j in range(2)): continue
                        Zn = mm(mm(C, [[tau*(i==j)-N[i][j] for j in range(2)] for i in range(2)]), Ci)
                        if any(Zn[i][j] % c for i in range(2) for j in range(2)): continue
                        G0 = [[G0n[i][j]//(c*c) for j in range(2)] for i in range(2)]
                        Z = [[Zn[i][j]//c for j in range(2)] for i in range(2)]
                        assert all(HC[i][j] % c == 0 for i in range(2) for j in range(2))
                        QHC = [[Q*HC[i][j]//c for j in range(2)] for i in range(2)]
                        T = [[1,0,0,0],[0,1,0,0],[0,0,Q*G0[0][0],Q*G0[0][1]],[0,0,Q*G0[1][0],Q*G0[1][1]]]
                        Mmu = [[N[0][0],N[0][1],QHC[0][0],QHC[0][1]],[N[1][0],N[1][1],QHC[1][0],QHC[1][1]],
                               [C[0][0],C[0][1],Z[0][0],Z[0][1]],[C[1][0],C[1][1],Z[1][0],Z[1][1]]]
                        yield X, C, G0, T, Mmu, c
            c += 1

def norm1(T):
    """all x (one per +-pair) with x^T T x = 1, T positive definite integral 4x4. Exact: integer pair
    reduction, then the box x_i^2 <= (T^-1)_ii, exact check."""
    n = 4
    T = [r[:] for r in T]; U = [[int(i == j) for j in range(n)] for i in range(n)]
    ch = True
    while ch:
        ch = False
        for i in range(n):
            for j in range(n):
                if i == j: continue
                q = (2*T[i][j] + T[j][j]) // (2*T[j][j])
                if q and T[i][i] - 2*q*T[i][j] + q*q*T[j][j] < T[i][i]:
                    for k in range(n): U[i][k] -= q*U[j][k]
                    # row/col op on T
                    for k in range(n): T[i][k] -= q*T[j][k]
                    for k in range(n): T[k][i] -= q*T[k][j]
                    ch = True
    # bounds via adjugate
    def minor(i):
        idx = [k for k in range(n) if k != i]
        m = [[T[a][b] for b in idx] for a in idx]
        return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
                + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
    mins = [minor(i) for i in range(n)]
    det = sum(T[0][j]*cof for j, cof in enumerate(_cof0(T)))
    bd = [isqrt(mins[i]//det) for i in range(n)]
    size = 1
    for b in bd: size *= 2*b+1
    if size > 3000:
        return [tuple(sum(y[i]*U[i][j] for i in range(n)) for j in range(n)) for _, y in enum_short_reduced(T, 1)]
    out = []
    import itertools
    for y in itertools.product(*[range(-b, b+1) for b in bd]):
        f = next((c for c in y if c), 0)
        if f <= 0: continue
        if sum(y[i]*T[i][j]*y[j] for i in range(n) for j in range(n)) == 1:
            out.append(tuple(sum(y[i]*U[i][j] for i in range(n)) for j in range(n)))
    return out

def _cof0(T):
    n = 4; res = []
    for j in range(n):
        idx = [k for k in range(n) if k != j]
        m = [[T[a][b] for b in idx] for a in (1, 2, 3)]
        d = (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
             + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
        res.append((-1)**j * d)
    return res

def _orig(T, U):
    raise RuntimeError('box too large')

def evaluate(fld, e, T, Mmu):
    """per edge: (#norm-1 pairs, values) ; uses T_{E'} = a T + b T Mmu."""
    TM = mm(T, Mmu)
    assert all(TM[i][j] == TM[j][i] for i in range(4) for j in range(4))
    al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']
    out = []
    for e2 in fld['edges']:
        lam = e2['dlt']/e['dlt']
        a, b = coords(lam, QF(al.D,1,0), fld['th'])
        Tp = [[a*T[i][j]+b*TM[i][j] for j in range(4)] for i in range(4)]
        assert all(t.denominator == 1 for r in Tp for t in r)
        Tp = [[int(t) for t in r] for r in Tp]
        sv = norm1(Tp)
        vals = []
        for x in sv:
            y0 = sum(x[i]*T[i][j]*x[j] for i in range(4) for j in range(4))
            m1 = sum(x[i]*TM[i][j]*x[j] for i in range(4) for j in range(4))
            y1 = F(m1 - y0*t1, t2)
            v = y0*al + y1*mu
            assert (e2['dlt']*v).trace() == 1 and v.is_tot_pos()
            if v not in vals: vals.append(v)
        out.append((len(sv), vals))
    return out

def classes(vals):
    reps = []
    for v in vals:
        if not any(same_square_class(v, r) for r in reps): reps.append(v)
    return len(reps)

def detG(G): return G[0][0]*G[1][1]-G[0][1]*G[1][0]

def edge_orbits(fld):
    """one edge per orbit of <sigma, eps> acting on edges mod (O^x)^2; also sigma-partner indices."""
    E = fld['edges']; usq = fld['eps']*fld['eps']
    def idx(d):
        d = normalize_unit(d, usq)
        for j, e in enumerate(E):
            if normalize_unit(e['dlt'], usq) == d: return j
        raise RuntimeError('edge not found')
    sig = [idx(e['dlt'].conj()) for e in E]
    ep = [idx(e['dlt']*fld['eps']) if fld['Ne'] > 0 else j for j, e in enumerate(E)]
    seen = set(); reps = []
    for j in range(len(E)):
        if j in seen: continue
        reps.append(j)
        orb = {j}; st = [j]
        while st:
            x = st.pop()
            for y in (sig[x], ep[x]):
                if y not in orb: orb.add(y); st.append(y)
        seen |= orb
    return reps, sig

def run(D, maximal=True, allpats=False):
    fld = field(D)
    reps, sig = edge_orbits(fld)
    best = 0; wit = None; nlat = 0; stats = {}
    for ei in reps:
        e = fld['edges'][ei]
        cur = None; group = []
        def flush(group):
            nonlocal best, wit, nlat
            if maximal:
                keep = []
                for g in group:
                    C = g[1]; c = g[5]; dom = False
                    for h in group:
                        if h[5] <= c: continue
                        C2 = h[1]
                        Ci = [[C[1][1], -C[0][1]], [0, C[0][0]]]
                        pr = mm(C2, Ci)
                        if all(pr[i][j] % c == 0 for i in range(2) for j in range(2)): dom = True; break
                    if not dom: keep.append(g)
                group = keep
            for X, C, G0, T, Mmu, c in group:
                nlat += 1
                ev = evaluate(fld, e, T, Mmu)
                allv = [v for _, vs in ev for v in vs]
                n = classes(allv)
                ks = tuple(k for k, _ in ev)
                key = (detG(G0), ks, tuple(len(v) for _, v in ev), n)
                stats[key] = stats.get(key, 0) + 1
                if n > best:
                    best = n; wit = dict(edge=ei, X=X, C=C, G0=G0, k=ks, nv=[len(v) for _, v in ev], vals=[[str(v) for v in vs] for _, vs in ev])
        for lat in lattices(e):
            if cur is not None and lat[0] != cur:
                flush(group); group = []
            cur = lat[0]; group.append(lat)
        flush(group)
    return dict(D=D, s=fld['s'], Q=[e['Q'] for e in fld['edges']], u=[e['u'] for e in fld['edges']], sig=sig, reps=reps, S2=best, wit=wit, nlat=nlat), stats

if __name__ == '__main__':
    out = sys.argv[1]
    for D in map(int, sys.argv[2:]):
        t = time.time()
        r, st = run(D)
        r['sec'] = round(time.time()-t, 1)
        r['pats'] = [dict(n=k[0], k=k[1], v=k[2], ssq=k[3], cnt=c) for k, c in sorted(st.items())]
        open(out, 'a').write(json.dumps(r)+'\n')
        print({k: v for k, v in r.items() if k != 'pats'}, flush=True)
