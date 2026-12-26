import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# PP* and second moments for primes p = 3 mod 4 (Theorem 11.3 model).
# For each indecomposable orbit beta (iota of them; I2 = {beta, beta*eps}, same norm):
#   C(beta) = classes f in Cl(-8p) containing an ideal of norm N(beta)   (= Phi of {c : beta |- c})
#   w(beta,f) = number of ideals of norm N(beta) in f
# PPstar = #{ordered (g,g') in I2 x I2, g != g', C(g) meets C(g')}  (the quantity G4 actually needs; PPstar <= PP)
# W2 = sum_f F(f)^2, F(f) = sum_{g in I2} w(g,f) ;  M2 = sum_f m(f)^2, m(f) = #{g in I2 : f in C(g)}
import sys, json
sys.path.insert(0, (_R + '/scripts'))
from r3_tools import cf_sqrt, indec_data, Sieve, norm_classes, h_neg, _is_prime, qf_pow, qf_compose, prime_form
from math import isqrt, log

def ideal_counts(n, fac, disc, cache):
    """dict class -> number of ideals of norm n in that class"""
    one = qf_pow((1, 0, -disc // 4), 0, disc)
    opts = {one: 1}
    for q, e in fac.items():
        leg = 0 if disc % q == 0 else (1 if pow(disc % q, (q - 1) // 2, q) == 1 else -1)
        if q == 2: leg = 0
        if leg == -1:
            if e % 2: return {}
            continue
        if q not in cache: cache[q] = prime_form(q, disc)
        P = cache[q]
        exps = [e % 2] if leg == 0 else range(-e, e + 1, 2)
        new = {}
        for o, k in opts.items():
            for x in exps:
                g = qf_compose(o, qf_pow(P, x, disc))
                new[g] = new.get(g, 0) + k
        opts = new
    return opts

def run(p, sv):
    cf = cf_sqrt(p)
    ind = indec_data(p, cf)
    disc = -8 * p; cache = {}
    C = []
    for (j, t, N) in ind:
        C.append(ideal_counts(N, sv.factor(N), disc, cache))
    iota = len(ind)
    # orbit-level membership lists
    L = {}
    for i, c in enumerate(C):
        for f in c: L.setdefault(f, 0); L[f] |= (1 << i)
    pairs_orb = 0   # ordered orbit pairs (i, i'), i != i', sharing a class
    for i, c in enumerate(C):
        m = 0
        for f in c: m |= L[f]
        pairs_orb += bin(m).count('1') - (1 if c else 0)
    nonempty = sum(1 for c in C if c)
    PPstar = 4 * pairs_orb + 2 * nonempty
    F = {}
    for c in C:
        for f, k in c.items(): F[f] = F.get(f, 0) + 2 * k
    W2 = sum(v * v for v in F.values())
    m = {f: 2 * bin(b).count('1') for f, b in L.items()}
    M2 = sum(v * v for v in m.values())
    h = h_neg(8 * p)
    return dict(p=p, s=len(cf[0]) - 1, iota=iota, h=h, PPstar=PPstar, W2=W2, M2=M2,
                mmax=max(m.values()) if m else 0, Fsum=sum(F.values()))

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2]); step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    sv = Sieve(4 * hi)
    k = 0
    for p in range(lo + (3 - lo) % 4, hi + 1, 4):
        if not _is_prime(p): continue
        k += 1
        if k % step: continue
        print(json.dumps(run(p, sv)), flush=True)
