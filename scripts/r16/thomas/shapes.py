"""For each rest-pair lattice and each maximal overlattice with tau_0 >= 5: cone-0 class shapes (Theorem R classes on the
target vectors, one representative per square class), rank of the isotropic lattice spanned by in-class differences."""
import sys, json
import numpy as np
from cap import pairlattice, rest_pairs, th, pari, cone_vectors, classes
def analyse(K, L, k):
    out, (P, Mq, Rr) = cone_vectors(K, L, k)
    n = len(out)
    # classes: p(v,w) != 0
    lab = list(range(n))
    def f(i):
        while lab[i] != i: i = lab[i]
        return i
    for i in range(n):
        for j in range(i+1, n):
            if P[i, j] != 0: lab[f(i)] = f(j)
    cl = {}
    for i in range(n): cl.setdefault(f(i), []).append(i)
    # square classes
    a = K.a; rho = K.rho; phi = a - rho; theta = rho*(rho - a)
    el = [rho**k*(1 + m*phi + nn*theta) for m, nn, _ in out]
    sq = []
    for i, x in enumerate(el):
        for j in range(i):
            if K.issq(x*el[j]): sq.append(sq[j]); break
        else: sq.append(i)
    shape = sorted([len({sq[i] for i in c}) for c in cl.values()], reverse=True)
    return n, shape, len(set(sq))
for a in map(int, sys.argv[1:]):
    K = th.Field(a); seen = set()
    for r in rest_pairs(a):
        G, cb, L0 = pairlattice(K, a, r)
        ml, ns = th.maximal_overlattices(K, G, cb, limit=3000)
        for cbm, sk in ml:
            L = th.lattice_from_cbasis(K, G, cbm)
            n0, s0, t0 = analyse(K, L, 0); n1, s1, t1 = analyse(K, L, 1)
            if max(t0, t1) >= 5:
                key = (tuple(r[0]), tuple(s0), tuple(s1), n0, n1)
                if key in seen: continue
                seen.add(key)
                print(a, 'delta', r[0], 'cone0 #vec', n0, 'shape', s0, 'cone1 #vec', n1, 'shape', s1, flush=True)
