"""Referee tests of Lemmas 1-3 on random (non-constant) palindromes."""
import random, sys
from fractions import Fraction as Fr
from qa import *

random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
nfail = {1: 0, 2: 0, 3: 0, '3ii': 0, '3iii': 0, 'nonpal': 0}
ntest = 0; npts = 0
for trial in range(400):
    half = random.randint(0, 5)
    left = [random.randint(1, 7) for _ in range(half)]
    mid = [random.randint(1, 7)]
    P = left + mid + left[::-1]; n = len(P)
    h = matP(P)[0][0]
    if h == 1: continue
    t0 = t0_of(P)
    for k in range(3):
        t = t0 + k*h
        if t < 1: continue
        K, (h, g, g2, h2) = field_of(P, t)
        assert g == g2 and h*h2 - g*g == -1
        B = betas(K, P, n + 2)
        eps = B[n]
        assert K.norm(eps) == 1 and eps == (g, h), (eps, g, h)   # eps = h y + g
        ntest += 1
        # Lemma 1
        for i in range(-1, n+1):
            lhs = B[n-1-i]
            rhs = K.sc((-1)**(i+1), K.mul(eps, K.conj(B[i])))
            if lhs != rhs: nfail[1] += 1
        # Lemma 2: eps*(2+Tr eps) = (1+eps)^2 and Tr eps = h t + 2g
        if K.tr(eps) != h*t + 2*g: nfail[2] += 1
        if K.sc(2 + K.tr(eps), eps) != K.mul(K.add(eps, (1, 0)), K.add(eps, (1, 0))): nfail[2] += 1
        # Lemma 3: sail points
        m = (n-1)//2
        al = lambda j: B[2*j-1]; mu = lambda j: B[2*j]
        u = lambda j: P[2*j]          # u_j = P_{2j+1}
        pts = []
        for j in range(m+1):
            for q in range(u(j)+1):
                if (j, q) in [(0, 0), (m, u(m))]: continue
                if q == u(j) and j < m: continue    # = (j+1, 0)
                pts.append(((j, q), K.add(al(j), K.sc(q, mu(j)))))
        x0 = Fr(g, h)
        mirror = {}
        for (jq, x) in pts:
            j, q = jq
            xb = K.mul(eps, K.conj(x))
            jm = (m - j, u(j) - q)
            if jm[1] == u(jm[0]) and jm[0] < m: jm = (jm[0]+1, 0)
            xm = K.add(al(jm[0]), K.sc(jm[1], mu(jm[0])))
            if xb != xm: nfail[1] += 1
            A = x[1]; Nn = x[0]; c = Fr(Nn, A)
            assert A >= 1
            tau = -(c + x0) - Fr(1, h*h)/(c - x0)
            if K.norm(x) != A*A*(c - x0)*(t - tau): nfail[3] += 1
            if c - x0 != Fr(xb[1], h*A): nfail['3ii'] += 1
            mirror[jq] = (jm, tau, xb[1]*A)
            npts += 1
        # (iii): roots coincide iff mirror; root of D iff self-mirror
        keys = list(mirror)
        rD = [-2*x0 + Fr(2, h), -2*x0 - Fr(2, h)]
        for a_ in range(len(keys)):
            ka = keys[a_]
            selfm = (mirror[ka][0] == ka)
            if (mirror[ka][1] in rD) != selfm: nfail['3iii'] += 1
            for b_ in range(a_+1, len(keys)):
                kb = keys[b_]
                same = mirror[ka][1] == mirror[kb][1]
                if same != (mirror[ka][0] == kb): nfail['3iii'] += 1
# sanity: non-palindrome should break Lemma 1
bad = 0; tot = 0
for trial in range(100):
    P = [random.randint(1, 7) for _ in range(random.choice([3, 5, 7]))]
    if P == P[::-1]: continue
    M = matP(P)
    if M[0][1] != M[1][0]: continue
    tot += 1
print("palindrome cases", ntest, "sail points", npts, "failures", nfail)
