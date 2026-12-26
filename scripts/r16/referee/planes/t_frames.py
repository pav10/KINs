import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Batch: frame lattices G = al_E I + mu_E X on O^2 (all edges E of an eps^2-domain, small X), D in [lo,hi].
Checks: Thm 7 bound + sail order on every non-split plane with >= 3 value orbits; Thm 3 on every pair of frames
in a common plane (T in GL2(Z), det(pI+qX) = 1, disc X' = disc X, which of T^T T / T T^T equals zeta(X)^{+-1});
Cor 4 (#frame edges per plane vs bound); Lemma 9' type: max classes in a plane."""
import sys, time, itertools
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from aud import *
def freebasis(f): z = QF(f.D, 0, 0); o = QF(f.D, 1, 0); return [[o, z], [f.om, z], [z, o], [z, f.om]]
def sqfree(n): return all(n % (p*p) for p in range(2, isqrt(n)+1))
lo, hi, R = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
tot = dict(lat=0, planes=0, viol=0, order_bad=0, framepairs=0, T_notGL=0, detbad=0, discbad=0, conv={}, cor4viol=0,
           maxratio7=0, maxratio4=0, maxj=0, cross_plane_same_alg=0)
for D in range(lo, hi+1):
    if isqrt(D)**2 == D or not sqfree(D): continue
    f = Fld(D); q = lambda k: QF(D, k, 0)
    for ei, e in enumerate(f.edges):
        al, mu = e['al'], e['mu']
        for x11, x12, x22 in itertools.product(range(-R, R+1), range(0, R+1), range(-R, R+1)):
            if x11 > x22: continue
            G = [[al + q(x11)*mu, q(x12)*mu], [q(x12)*mu, al + q(x22)*mu]]
            dt = G[0][0]*G[1][1] - G[0][1]*G[0][1]
            if not (G[0][0].is_tot_pos() and G[1][1].is_tot_pos() and dt.is_tot_pos()): continue
            L = Lat(f, G, freebasis(f)).enum(); tot['lat'] += 1
            Ps = planes(L)
            for P in Ps:
                tot['maxj'] = max(tot['maxj'], P['j'])
                if P['split']: continue
                tot['planes'] += 1
                okm, mono = sail_order_ok(L, P)
                if not (okm and mono): tot['order_bad'] += 1
                tot['maxratio7'] = max(tot['maxratio7'], P['j']/P['bound'])
                if P['j'] > P['bound']: tot['viol'] += 1; print('VIOL7', D, ei, (x11, x12, x22), P['j'], P['bound'])
            # frames
            frames = []
            for ej, lst in enumerate(L.per_edge):
                dl = f.edges[ej]['dl']
                for a, b in itertools.combinations(lst, 2):
                    va, vb = L.vec(a), L.vec(b)
                    if not (dl*L.B(va, vb)).trace() == 0: continue
                    if det2(va, vb).is_zero(): continue
                    frames.append((ej, va, vb))
            # pair frames in common planes (with unit shift)
            plane_edges = {}
            for i1, (e1, v1, v2) in enumerate(frames):
                E1 = f.edges[e1]; dt12 = det2(v1, v2)
                Xm = []
                for (s_, t_) in ((v1, v1), (v1, v2), (v2, v2)):
                    c = L.B(s_, t_) - (E1['al'] if s_ is t_ else q(0))
                    r = c/E1['mu']; assert r.b == 0 and r.a.denominator == 1; Xm.append(int(r.a))
                X = [[Xm[0], Xm[1]], [Xm[1], Xm[2]]]; A_ = X[0][0] + X[1][1]; B_ = X[0][0]*X[1][1] - X[0][1]**2; DD = A_*A_ - 4*B_
                for i2, (e2, w1, w2) in enumerate(frames):
                    if i2 == i1: continue
                    C = [[det2(w, v2)/dt12, det2(v1, w)/dt12] for w in (w1, w2)]
                    ent = [z for r in C for z in r if not z.is_zero()]
                    ms = [f.unit_exp(z) for z in ent]
                    if any(m is None for m in ms) or len(set(ms)) != 1: continue
                    m = -ms[0]; ek = f.epsk(m)
                    T = [[ek*z for z in r] for r in C]
                    assert all(z.b == 0 for r in T for z in r)
                    T = [[r[0].a, r[1].a] for r in T]
                    tot['framepairs'] += 1
                    if not all(z.denominator == 1 for r in T for z in r) or abs(T[0][0]*T[1][1] - T[0][1]*T[1][0]) != 1: tot['T_notGL'] += 1
                    dp = f.edges[e2]['dl']/(ek*ek)   # edge eps^{2m} E_e2
                    p = int((dp*E1['al']).trace()); qq = int((dp*E1['mu']).trace())
                    Z = [[p + qq*X[0][0], qq*X[0][1]], [qq*X[0][1], p + qq*X[1][1]]]
                    if Z[0][0]*Z[1][1] - Z[0][1]**2 != 1: tot['detbad'] += 1
                    # X' of frame 2 shifted
                    E2 = f.edges[e2]; u1, u2 = [ek*c for c in w1], [ek*c for c in w2]
                    al2, mu2 = E2['al']*ek*ek, E2['mu']*ek*ek
                    Xp = []
                    for (s_, t_) in ((u1, u1), (u1, u2), (u2, u2)):
                        c = L.B(s_, t_) - (al2 if s_ is t_ else q(0)); r = c/mu2; assert r.b == 0; Xp.append(r.a)
                    DDp = (Xp[0] + Xp[2])**2 - 4*(Xp[0]*Xp[2] - Xp[1]**2)
                    if DDp != DD: tot['discbad'] += 1
                    TT = [[sum(T[k][i]*T[k][j] for k in range(2)) for j in range(2)] for i in range(2)]   # T^T T
                    TTt = [[sum(T[i][k]*T[j][k] for k in range(2)) for j in range(2)] for i in range(2)]  # T T^T
                    Zi = [[Z[1][1], -Z[0][1]], [-Z[1][0], Z[0][0]]]
                    for nm, M_ in (('TtT', TT), ('TTt', TTt)):
                        for nz, Z_ in (('zeta', Z), ('zeta^-1', Zi)):
                            if M_ == Z_: tot['conv'][nm + '=' + nz] = tot['conv'].get(nm + '=' + nz, 0) + 1
                    key = (i1,)
                    plane_edges.setdefault(i1, set()).add((e2, m))
                if DD > 0 and isqrt(DD)**2 != DD:
                    edges_here = len(plane_edges.get(i1, set())) + 1
                    # eta_DD
                    y = 1
                    while True:
                        xx = DD*y*y + 4; r = isqrt(xx)
                        if r*r == xx: break
                        y += 1
                    etaDD = (r + y*DD**.5)/2
                    dE = (L.B(v1, v1)*L.B(v2, v2) - L.B(v1, v2)*L.B(v1, v2)).norm()
                    b4 = 1 + log(f.Delta/(4*float(dE)**.5))/log(etaDD)
                    tot['maxratio4'] = max(tot['maxratio4'], edges_here/b4)
                    if edges_here > b4 + 1e-9: tot['cor4viol'] += 1; print('VIOL4', D, ei, X, edges_here, b4)
    print(D, tot, flush=True)
