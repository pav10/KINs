import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# Tests of the lemmas used in Theorem A (proofs.txt):
#  W  (window): every indecomposable beta_{j,t} has Q_{j+1} < sqrt p - u  (u = Q_{j+1} t - P_{j+1}), i.e. u in (-sqrt p, N - sqrt p)
#  R  (per-norm): #{orbits with norm n} <= rho_p(n) = #{u mod n : u^2 = p mod n}
#  E  (edges): #{k mod s : Q_k = Q} <= rho_p(Q)
#  F  (forms): for every orbit with N in x^2+2y^2, every class f in C(beta) represents N (trivial by construction) and
#     the per-class count m(f) restricted to N < T is <= 2 * sum_{n<T, f rep n} rho_p(n)
import sys, json
sys.path.insert(0, (_R + '/scripts'))
from r3_tools import cf_sqrt, indec_data, Sieve, _is_prime, qf_reduce
from math import isqrt, sqrt, log
sys.path.insert(0, '.')
from pp import ideal_counts

def rho(n, p):
    return sum(1 for u in range(n) if (u*u - p) % n == 0)

def forms(disc):
    out = []
    A = isqrt(-disc // 3) + 1
    for a in range(1, A + 1):
        for b in range(-a + 1, a + 1):
            if (b*b - disc) % (4*a): continue
            c = (b*b - disc) // (4*a)
            if c < a or (a == c and b < 0): continue
            out.append((a, b, c))
    return out

def reps_upto(f, T):
    a, b, c = f
    S = set()
    Y = isqrt(int(4*a*T/(4*a*c - b*b))) + 2
    for y in range(-Y, Y+1):
        X = isqrt(int(T/a)) + 2 + abs(b*y)//(2*a) + 1
        for x in range(-X, X+1):
            v = a*x*x + b*x*y + c*y*y
            if 0 < v < T: S.add(v)
    return S

bad = {'W':0,'R':0,'E':0,'F':0}
worst = []
lo, hi, step = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
sv = Sieve(4*hi); k = 0
for p in range(lo + (3-lo)%4, hi+1, 4):
    if not _is_prime(p): continue
    k += 1
    if k % step: continue
    a_, P, Q = cf_sqrt(p); s = len(a_)-1; r = sqrt(p)
    byn = {}
    for j in range(0, s, 2):
        for t in range(a_[j+1]):
            u = Q[j+1]*t - P[j+1]; N = Q[j] + 2*t*P[j+1] - t*t*Q[j+1]
            if not (Q[j+1] < r - u and -r < u < N - r): bad['W'] += 1
            byn[N] = byn.get(N, 0) + 1
    rc = {}
    for n, c in byn.items():
        if n <= 5000 or k % 10 == 0:
            if c > rho(n, p): bad['R'] += 1
    cntQ = {}
    for kk in range(1, s+1): cntQ[Q[kk]] = cntQ.get(Q[kk], 0) + 1
    for q, c in cntQ.items():
        if c > rho(q, p): bad['E'] += 1
    if p < 3000:
        # F: per class, orbits with N < T  vs  sum rho over represented n < T
        disc = -8*p; cache = {}
        ind = indec_data(p, (a_, P, Q))
        T = p ** (2/3)
        m = {}
        for (j, t, N) in ind:
            if N >= T: continue
            for f in ideal_counts(N, sv.factor(N), disc, cache):
                m[f] = m.get(f, 0) + 1
        for f, c in m.items():
            bound = sum(rho(n, p) for n in reps_upto(f, T))
            if c > bound: bad['F'] += 1
print(bad, 'primes tested', k // step)
