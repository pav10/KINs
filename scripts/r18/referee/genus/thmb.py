import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# Referee model check of Theorem B's assembly on the genus G (p prime = 3 mod 4, Theorem 11.3 model, r = 1, Delta = 8p).
# For every class f with nu(f) > 0 and several Y: split represented square classes into A / B1 / B2 as in the proof,
# check each piece against its lemma, the per-edge bound 3, and nu(f) <= explicit Theorem B bound.
import sys, json, random
sys.path.insert(0, (_R + '/scripts'))
from r3_tools import cf_sqrt, indec_data, Sieve, _is_prime, field, norm_classes, rep_x2_2y2, sqfree
from math import isqrt, sqrt, log

_SV = None
def rho(n, p):
    r = 1
    for q, e in _SV.factor(n).items():
        if q == 2: r *= 1 if e == 1 else 0
        elif q == p: r *= 1 if e == 1 else 0
        else: r *= 1 + (1 if pow(p % q, (q - 1)//2, q) == 1 else -1)
        if r == 0: return 0
    return r

def values_y_nonzero(f, T):
    a, b, c = f; S = set(); disc = 4*a*c - b*b
    Ymax = isqrt(int(4*a*T/disc)) + 1
    for y in range(1, Ymax + 1):
        # a x^2 + b x y + c y^2 < T
        X = isqrt(int(T/a)) + abs(b*y)//(2*a) + 2
        for x in range(-X, X + 1):
            v = a*x*x + b*x*y + c*y*y
            if 0 < v < T: S.add(v)
    return S

def omega(n, sv):
    return len(sv.factor(n)) if n > 1 else 0

lo, hi, cnt, seed = map(int, sys.argv[1:5])
random.seed(seed)
primes = [p for p in range(lo + (3 - lo) % 4, hi, 4) if _is_prime(p)]
primes = sorted(random.sample(primes, min(cnt, len(primes))))
sv = Sieve(4*hi); _SV = sv
viol = dict(edge=0, A=0, B1=0, B2=0, total=0, totalformula=0); ntest = 0; tight = 0.0
for p in primes:
    a_, P, Q = cf = cf_sqrt(p); s = len(a_) - 1
    ind = indec_data(p, cf)
    rec = field(p, sv, need_reps=True)
    disc = -8*p; cache = {}
    # orbit index -> (j, t, N); classes of each orbit
    orb = {(j, t): N for (j, t, N) in ind}
    ncl = {}
    def classes_of(N):
        if N not in ncl:
            ncl[N] = norm_classes(N, sv.factor(N), disc, cache) if rep_x2_2y2(sv.factor(N)) else set()
            ncl[N] = ncl[N] or set()
        return ncl[N]
    forms = set()
    for (j, t, N) in ind: forms |= classes_of(N)
    sqcls = rec['members']    # list of lists (j, t, twice, N)
    for f in forms:
        a = f[0]
        rep_cls = [mem for mem in sqcls if any(f in classes_of(n) for (j, t, tw, n) in mem)]
        nu = len(rep_cls)
        # per-edge (element level): edge (xi, j): t = 0..a_{j+1} (endpoint = beta_{j+2,0})
        for j in range(0, s, 2):
            c = sum(1 for t in range(a_[j+1]) if f in classes_of(orb[(j, t)]))
            c += 1 if f in classes_of(orb[((j + 2) % s, 0)]) else 0
            if c > 3: viol['edge'] += 1; print('EDGE', p, f, j, c)
        best = None
        for Y in sorted(set([1, 2, 3, 5, 8, 13, 21, int(p**0.25) + 1, int(p**(1/3)) + 1, int(sqrt(p)) + 1])):
            T = p / Y
            nA = nB1 = 0; B2el = set()
            a0 = sqfree(sv.factor(a))
            for mem in rep_cls:
                repm = [(j, t, tw, n) for (j, t, tw, n) in mem if f in classes_of(n)]
                if any(Q[j + 1] <= Y for (j, t, tw, n) in repm): nA += 1; continue
                j, t, tw, n = repm[0]
                assert n < T
                if sqfree(sv.factor(n)) == a0: nB1 += 1
                else: B2el.add((j, t, tw))
            nedges = sum(1 for j in range(0, s, 2) if Q[j + 1] <= Y) * 2
            if nA > 3*nedges: viol['A'] += 1
            if nB1 > 2**omega(a0, sv) * 1 * 2: viol['B1'] += 1; print('B1', p, f, Y, nB1)
            V = values_y_nonzero(f, T)
            rstar = max([rho(n, p) for n in range(1, int(T) + 1)]) if T < 200000 else None
            # elements in B2: norms must lie in V
            if any(orb[(j, t)] not in V for (j, t, tw) in B2el): viol['B2'] += 1; print('B2norm', p, f, Y)
            perN = {}
            for (j, t, tw) in B2el: perN[orb[(j, t)]] = perN.get(orb[(j, t)], 0) + 1
            if any(c > 2*rho(n, p) for n, c in perN.items()): viol['B2'] += 1; print('B2rho', p, f, Y)
            sumrho = sum(rho(q, p) for q in range(1, Y + 1))
            exact = 6*sumrho + 2*sum(rho(n, p) for n in V) + 2**omega(a0, sv) * 2
            if nu > exact: viol['total'] += 1; print('TOTAL', p, f, Y, nu, exact)
            if rstar is not None:
                formula = 6*sumrho + 2*rstar*(4*T/sqrt(8*p) + 1.52*sqrt(T)*(8*p)**-0.25) + 2**omega(a0, sv)*2
                if nu > formula: viol['totalformula'] += 1; print('FORMULA', p, f, Y, nu, formula)
                best = formula if best is None else min(best, formula)
        if best: tight = max(tight, nu / best)
        ntest += 1
print('primes', len(primes), 'classes tested', ntest, viol, 'max nu/min_Y bound', round(tight, 3))
