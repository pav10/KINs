import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# Synthetic split planes: M = O f+ + O f- + O g, g = (a f+ + b f-)/N, Gram diag(Lp, Lm) (f+ _|_ f-).
# Plane L = M ∩ (Q f+ + Q f-) is split (rational eigenlines f+-).  Check Theorem S:
#   #values in L <= 2 + max(1, 2 + log(sqrt(Delta DD)/(2 N(d)^{1/4}))/log phi)   and the structural claims.
import sys, itertools, random
sys.path.insert(0, _R+'/scripts/r16/referee/planes')
from aud import *
def hnf_rows(rows):
    # rows: list of rational vectors (Fractions); return Z-basis of their Z-span (rank 4)
    den = 1
    for r in rows:
        for x in r: den = den*x.denominator//gcd(den, x.denominator)
    A = [[int(x*den) for x in r] for r in rows]; m = len(A[0]); B = []; 
    piv = 0
    for c in range(m):
        # gcd-reduce column c among rows piv..
        rowsc = [i for i in range(piv, len(A)) if A[i][c] != 0]
        if not rowsc: continue
        while True:
            rowsc = [i for i in range(piv, len(A)) if A[i][c] != 0]
            if len(rowsc) <= 1: break
            i0 = min(rowsc, key=lambda i: abs(A[i][c]))
            for i in rowsc:
                if i != i0:
                    qq = A[i][c]//A[i0][c]; A[i] = [x - qq*y for x, y in zip(A[i], A[i0])]
        i0 = rowsc[0]; A[piv], A[i0] = A[i0], A[piv]; piv += 1
    return [[F(x, den) for x in A[i]] for i in range(piv)]
def run(D, Lp, Lm, N, a, b, out):
    f = Fld(D); om = f.om; z = QF(D, 0, 0); o = QF(D, 1, 0)
    def tov(v):  # K^2 -> Q^4 in basis (1, om) per coordinate
        r = []
        for c in v: y = c.b/om.b; x = c.a - y*om.a; r += [x, y]
        return r
    g = [QF(D, F(a, N), 0), QF(D, F(b, N), 0)]
    gens = [[o, z], [om, z], [z, o], [z, om], g, [om*g[0], om*g[1]]]
    rows = hnf_rows([tov(v) for v in gens]); assert len(rows) == 4
    zb = [[QF(D, r[0], 0) + om*r[1], QF(D, r[2], 0) + om*r[3]] for r in rows]
    G = [[Lp, z], [z, Lm]]
    try: L = Lat(f, G, zb).enum()
    except AssertionError: return None
    best = None
    for P in planes(L):
        if not P['split']: continue
        if P['DD'] == 0: out.append(('DD0', D)); continue
        bd = 2 + max(1, 2 + (0.5*log(f.Delta) + 0.5*log(P['DD']) - log(2) - 0.25*log(P['Nd']))/log(PHI))
        nvals = len(set((L.B(v, v).a, L.B(v, v).b) for v in [[c0*P['basis'][0][0] + c1*P['basis'][1][0], c0*P['basis'][0][1] + c1*P['basis'][1][1]] for c0, c1 in P['coords']]))
        ok = okm = None
        out.append((D, N, a, b, str(Lp), str(Lm), P['j'], nvals, P['classes'], round(bd, 2), nvals <= bd))
    return L
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
res = []; viol = 0; mx = 0
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 200):
    D = random.choice([d for d in range(2, 200) if isqrt(d)**2 != d and all(d % (p*p) for p in range(2, 15))])
    f = Fld(D); N = random.randint(2, 9)
    # tp lam1, lam2 small, then Lp = N lam1, Lm = N lam2 with a^2 lam1 + b^2 lam2 = 0 mod N
    def rtp():
        while True:
            x = QF(D, random.randint(1, 40), random.randint(-6, 6))
            if x.is_tot_pos(): return x
    for _ in range(50):
        l1, l2 = rtp(), rtp(); a, b = random.randint(1, N-1), random.randint(1, N-1)
        s = l1*a*a + l2*b*b
        if (s.a % N == 0 and s.b % N == 0) and gcd(gcd(a, b), N) == 1: break
    else: continue
    out = []
    run(D, l1*N, l2*N, N, a, b, out)
    for r in out:
        if r[0] == 'DD0': print('DD0', r); continue
        mx = max(mx, r[7]);
        if not r[-1]: viol += 1; print('VIOL', r, flush=True)
        elif r[7] >= 4: print(r, flush=True)
print('max values in a split plane', mx, 'violations', viol)
