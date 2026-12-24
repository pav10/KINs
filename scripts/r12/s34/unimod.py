"""Unimodular classical binary lattices over K=Q(sqrt D), N(eps)=-1, via quaternion pairs (Theorem U).
M = Z^4, T_{delta0} = I, sqrt(D) acts as Y = L_A R_B (|A|^2|B|^2 = D; A = B mod 2 if D = 1 mod 4).
Edge E: T_E = a I + b X, lambda_E = delta_E/delta_0 = a + b theta."""
import sys, json, time
sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix"))
sys.path.insert(0, __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts", "r11", "edges"))
from fractions import Fraction as F
from math import isqrt, gcd
from rqf import QF, same_square_class
from edgemodel import field, coords, norm1, classes
from quat import LR, reps3

def setup(D):
    fld = field(D)
    assert fld['Ne'] == -1
    E = fld['edges']
    i0 = [i for i, e in enumerate(E) if e['Q'] == 1]
    assert len(i0) == 1
    e0 = E[i0[0]]; th = fld['th']; one = QF(D, 1, 0)
    lam = []
    for e in E:
        a, b = coords(e['dlt']/e0['dlt'], one, th)
        assert a.denominator == 1 and b.denominator == 1
        lam.append((int(a), int(b)))
    # dual basis for values: Q(v) from (Tr(d0 Q), Tr(d0 th Q)) = (n, m): Q = n*al0 + ((m - n t1)/t2) mu0
    return fld, i0[0], lam

def pairs(D):
    for d1 in range(1, isqrt(D)+1):
        if D % d1: continue
        for (dA, dB) in ((d1, D//d1),) if d1*d1 == D else ((d1, D//d1), (D//d1, d1)):
            RA = reps3(dA); RB = reps3(dB); seen = set()
            for A in RA:
                key = tuple(sorted(map(abs, A)))
                if key in seen: continue
                seen.add(key)
                A = tuple(sorted(map(abs, A)))
                for B in RB:
                    if D % 4 == 1 and any((A[l]-B[l]) % 2 for l in range(3)): continue
                    yield A, B

def lattice(D, fld, i0, lam, A, B):
    Y = LR(A, B)
    assert all(Y[i][j] == Y[j][i] for i in range(4) for j in range(4))
    if D % 4 == 1:
        X = [[(Y[i][j] + (i == j)) // 2 for j in range(4)] for i in range(4)]
        assert all((Y[i][j] + (i == j)) % 2 == 0 for i in range(4) for j in range(4))
    else:
        X = Y
    e0 = fld['edges'][i0]; t1, t2 = e0['t1'], e0['t2']
    out = []
    for (a, b), e in zip(lam, fld['edges']):
        Tp = [[a*(i == j) + b*X[i][j] for j in range(4)] for i in range(4)]
        sv = norm1(Tp)
        vals = []
        for x in sv:
            n = sum(c*c for c in x)
            m = sum(x[i]*X[i][j]*x[j] for i in range(4) for j in range(4))
            v = n*e0['al'] + F(m - n*t1, t2)*e0['mu']
            assert (e['dlt']*v).trace() == 1 and v.is_tot_pos() and v.is_integral()
            if v not in vals: vals.append(v)
        out.append((len(sv), vals))
    return X, out

def run(D, need=0):
    fld, i0, lam = setup(D)
    best = 0; wit = None; n = 0; pats = {}
    for A, B in pairs(D):
        X, ev = lattice(D, fld, i0, lam, A, B)
        n += 1
        allv = [v for _, vs in ev for v in vs]
        c = classes(allv)
        key = (tuple(k for k, _ in ev), tuple(len(v) for _, v in ev), c)
        pats[key] = pats.get(key, 0) + 1
        if c > best:
            best = c; wit = dict(A=A, B=B, k=key[0], nv=key[1], vals=[[str(v) for v in vs] for _, vs in ev])
    return dict(D=D, s=fld['s'], u=[e['u'] for e in fld['edges']], Q=[e['Q'] for e in fld['edges']], i0=i0,
                Suni=best, n=n, wit=wit, pats=[dict(k=k[0], nv=k[1], c=k[2], cnt=v) for k, v in sorted(pats.items())])

if __name__ == '__main__':
    out = sys.argv[1]
    for D in map(int, sys.argv[2:]):
        t = time.time(); r = run(D); r['sec'] = round(time.time()-t, 1)
        open(out, 'a').write(json.dumps(r)+'\n')
        print(D, r['s'], r['u'], r['Q'], 'Suni', r['Suni'], 'n', r['n'], r['sec'], [(p['k'], p['nv'], p['c'], p['cnt']) for p in r['pats'] if p['c'] >= r['Suni']-1], flush=True)
