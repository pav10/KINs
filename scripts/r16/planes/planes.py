import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""For all edge-model lattices (every classical binary M with a two-value edge), D in [lo,hi] squarefree:
group the frames (T_E-orthonormal pairs with distinct values) of M by (a) strict Q-plane Qv1+Qv2 and
(b) projective plane (up to K^x scaling).  Checks the pencil criterion (Thm P) on every pair of frames in one
strict plane: mu_{E2} = b al_{E1} + d mu_{E1}  =>  det(d I - b X1) = 1.
Output per D: s, max over lattices of m2, max #strict planes, max #projective planes carrying frames."""
import sys, os, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _R+'/scripts/r11/edges'); sys.path.insert(0, _R+'/src')
from edgemodel import field, edge_orbits, lattices, mm, norm1, coords
from rqf import QF

def rref(rows):
    M = [[F(x) for x in r] for r in rows]; piv = []; r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; pv = M[r][c]; M[r] = [x/pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f*b for a, b in zip(M[i], M[r])]
        r += 1
        if r == len(M): break
    return tuple(tuple(x) for x in M[:r])

def analyse_lattice(fld, e, T, Mmu):
    TM = mm(T, Mmu); al, mu, t1, t2 = e['al'], e['mu'], e['t1'], e['t2']; D = fld['D']
    def Bf(x, y):
        y0 = sum(x[i]*T[i][j]*y[j] for i in range(4) for j in range(4))
        m1 = sum(x[i]*TM[i][j]*y[j] for i in range(4) for j in range(4))
        return y0*al + F(m1 - y0*t1, t2)*mu
    frames = []   # (edge j, x, y, Gram)
    for j, e2 in enumerate(fld['edges']):
        lam = e2['dlt']/e['dlt']
        a, b = coords(lam, QF(D, 1, 0), fld['th'])
        Tp = [[int(a*T[i][k]+b*TM[i][k]) for k in range(4)] for i in range(4)]
        sv = norm1(Tp)
        for p in range(len(sv)):
            for q in range(p+1, len(sv)):
                x, y = sv[p], sv[q]
                bxy = Bf(x, y)
                if (e2['dlt']*bxy).trace() != 0: continue
                vx, vy = Bf(x, x), Bf(y, y)
                if vx == vy: continue
                if (vx*vy-bxy*bxy).is_zero(): continue
                frames.append((j, x, y, [[vx, bxy], [bxy, vy]]))
    m2 = len(set(f[0] for f in frames))
    # strict planes
    strict = {}
    for f in frames:
        strict.setdefault(rref([f[1], f[2]]), []).append(f)
    # projective classes: T = Gram(w,v) Gram(v,v)^-1 in K^x GL2(Q)?
    def proj_same(f, g):
        Gv = f[3]; xs = [f[1], f[2]]; ws = [g[1], g[2]]
        C = [[Bf(w, v) for v in xs] for w in ws]
        det = Gv[0][0]*Gv[1][1] - Gv[0][1]*Gv[1][0]
        Gi = [[Gv[1][1]/det, -Gv[0][1]/det], [-Gv[1][0]/det, Gv[0][0]/det]]
        Tm = [[C[i][0]*Gi[0][k] + C[i][1]*Gi[1][k] for k in range(2)] for i in range(2)]
        ent = [Tm[0][0], Tm[0][1], Tm[1][0], Tm[1][1]]
        ref = next(z for z in ent if not z.is_zero())
        if not all((z/ref).b == 0 for z in ent): return 0
        return 2 if unitlike(ref) else 1
    def unitlike(c):
        # c in Q^x O^x ?  scale to primitive element of O and test norm +-1
        from math import gcd
        if D % 4 == 1:
            x, y = c.a - c.b, 2*c.b          # c = x + y*(1+sqrtD)/2
        else:
            x, y = c.a, c.b
        den = x.denominator*y.denominator//gcd(x.denominator, y.denominator)
        X, Y = int(x*den), int(y*den); g = gcd(X, Y); X//=g; Y//=g
        c0 = QF(D, X + F(Y,2), F(Y,2)) if D % 4 == 1 else QF(D, X, Y)
        return abs(c0.norm()) == 1
    reps = []; ureps = []
    for f in frames:
        if not any(proj_same(r, f) for r in reps): reps.append(f)
        if not any(proj_same(r, f) == 2 for r in ureps): ureps.append(f)
    # pencil check within strict planes
    bad = 0; checked = 0
    for P, fs in strict.items():
        for f in fs:
            j1 = f[0]; e1 = fld['edges'][j1]; G = f[3]
            X = [[coords(G[i][k] - (e1['al'] if i == k else QF(D, 0, 0)), e1['al'], e1['mu']) for k in range(2)] for i in range(2)]
            assert all(z[0] == 0 and z[1].denominator == 1 for r in X for z in r)
            X = [[int(z[1]) for z in r] for r in X]; A = X[0][0]+X[1][1]; B = X[0][0]*X[1][1]-X[0][1]**2
            for g in fs:
                if g is f: continue
                e2 = fld['edges'][g[0]]
                bb, dd = coords(e2['mu'], e1['al'], e1['mu'])
                checked += 1
                if dd*dd - A*bb*dd + B*bb*bb != 1: bad += 1
    return m2, len(ureps), len(reps), checked, bad, [len(fs) for fs in strict.values()]

def main(lo, hi):
    for D in range(lo, hi+1):
        r = int(D**.5)
        if r*r == D or any(D % (p*p) == 0 for p in range(2, r+1)): continue
        fld = field(D); reps, sig = edge_orbits(fld)
        best = dict(m2=0, strict=0, proj=0, m2arg=None); chk = bad = 0; arg = None
        for ei in reps:
            e = fld['edges'][ei]
            for X, C, G0, T, Mmu, c in lattices(e):
                m2, ns, npj, ck, bd, sizes = analyse_lattice(fld, e, T, Mmu)
                chk += ck; bad += bd
                if m2 > best['m2']: best['m2'] = m2; best['m2arg'] = dict(edge=ei, X=X, C=C, unitplanes=ns, projplanes=npj)
                if npj > best['proj']: best['proj'] = npj; arg = dict(edge=ei, X=X, C=C, m2=m2, sizes=sizes)
                best['strict'] = max(best['strict'], ns)
        print(json.dumps(dict(D=D, s=fld['s'], **best, pencil_checked=chk, pencil_bad=bad, argmax_proj=arg)), flush=True)

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
