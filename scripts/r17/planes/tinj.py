import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# Lemma G1 test: for D = p = 3 mod 4 prime, the map (indecomposable orbit beta_{j,t}) -> (u, N) with
# u = Q_{j+1} t - P_{j+1}, N = N(beta), N Q_{j+1} = p - u^2, is injective; and the ideal (beta) = [N, -u + sqrt p]
# (i.e. N | p - u^2 and beta ≡ multiple of (-u + sqrt p)?? check: x + y sqrt p in ideal [N, c + sqrt p] iff N | x - c y).
# Also report  S3(p) = sum_{|u|<sqrt p} d_3(p - u^2)  vs sqrt(p) log(p)^2 and the bound 4 S3/h(-8p) vs avg.
import sys
sys.path.insert(0, _R+'/scripts')
from r3_tools import cf_sqrt, _is_prime, convergents_big, element
from math import isqrt, log
def d3(n):
    r = 1; m = n; q = 2
    while q*q <= m:
        e = 0
        while m % q == 0: m //= q; e += 1
        r *= (e+1)*(e+2)//2; q += 1
    if m > 1: r *= 3
    return r
bad = 0; tot = 0
for p in range(7, int(sys.argv[1]), 4):
    if not _is_prime(p): continue
    a, P, Q = cf_sqrt(p); s = len(a) - 1
    # convergents p_k, q_k
    pk = [a[0], a[0]*a[1] + 1]; qk = [1, a[1]]
    for k in range(2, s+1): pk.append(a[k]*pk[-1] + pk[-2]); qk.append(a[k]*qk[-1] + qk[-2])
    seen = {}
    for j in range(0, s, 2):
        for t in range(a[j+1]):
            u = Q[j+1]*t - P[j+1]; N = Q[j] + 2*t*P[j+1] - t*t*Q[j+1]
            assert N*Q[j+1] == p - u*u
            # beta = alpha_{j-1} + t alpha_j, alpha_k = p_k + q_k sqrt p, alpha_{-1} = 1
            x0, y0 = (1, 0) if j == 0 else (pk[j-1], qk[j-1])
            x, y = x0 + t*pk[j], y0 + t*qk[j]
            assert x*x - p*y*y == N
            sgn = '+' if (x - u*y) % N == 0 else ('-' if (x + u*y) % N == 0 else '?')
            key = (u, N); tot += 1
            if key in seen: bad += 1
            seen[key] = sgn
            if sgn != '+': print('sign', p, j, t, sgn)
    if p < 60 or p in (691, 5419):
        S3 = sum(d3(p - u*u) for u in range(-isqrt(p), isqrt(p)+1))
        print(p, 's', s, 'S3/(sqrt p log^2 p)', round(S3/(p**.5*log(p)**2), 3))
print('orbits', tot, 'collisions', bad)
