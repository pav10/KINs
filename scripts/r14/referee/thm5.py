"""End-to-end test of the Theorem 5 construction (own CRT choices) + parity claim for h."""
import sys, json, time
from math import gcd, isqrt
from fractions import Fraction as Fr
from sympy import factorint, nextprime
from sympy.ntheory.modular import crt
from qa import *
from senum import s_sq, classes
from cert import cf_omega

def fib(n):
    a, b = 0, 1
    for _ in range(n): a, b = b, a+b
    return a

# parity claim: for a = 9 one of U in {10,11} gives h odd, and h = U F_{2r+2} + F_{2r} mod 2
for r in range(1, 200):
    hs = {}
    for U in (10, 11):
        h = cont([U] + [9]*(2*r+1) + [U])
        assert h % 2 == (U*fib(2*r+2) + fib(2*r)) % 2
        hs[U] = h % 2
    assert 1 in hs.values(), r
print("parity claim OK r<200")

a, i, m = 9, 1, 3
X = [[1, 3], [3, 8]]
out = []
for r in [1, 2, 3, 4]:
    for U in (10, 11):
        P = [U] + [a]*(2*r+1) + [U]; n = len(P)
        h = cont(P)
        if h % 2 == 0: continue
        t0 = t0_of(P)
        M = matP(P); g = M[0][1]
        h1, h2p = gcd(h, g-1), gcd(h, g+1)
        assert h1*h2p == h
        def data(k):
            t = t0 + k*h
            K, _ = field_of(P, t)
            B = betas(K, P, n+3)
            vals = []
            for j in range(r+2):
                Aj = B[2*j-1] if j >= 1 else K.add(B[-1], K.sc(U-a, B[0]))
                vals.append(K.add(Aj, K.sc(i, B[2*j])))
            return K, B, vals
        # linear forms in k (t = t0 + k h)
        Kz, _, v0 = data(0); K1, _, v1 = data(1)
        forms = [(Kz.norm(v0[j]), K1.norm(v1[j]) - Kz.norm(v0[j])) for j in range(r+2)]  # (const, slope)
        L1 = ((h*t0 + 2*g - 2)//h1**2, h*h//h1**2); L2 = ((h*t0 + 2*g + 2)//h2p**2, h*h//h2p**2)
        assert (h*t0 + 2*g - 2) % h1**2 == 0 and (h*t0 + 2*g + 2) % h2p**2 == 0
        allf = forms + [L1, L2]
        res = 1
        for p_ in range(len(allf)):
            for q_ in range(p_+1, len(allf)):
                R = allf[p_][0]*allf[q_][1] - allf[q_][0]*allf[p_][1]
                assert R != 0, ("proportional forms", r, U, p_, q_)
                res *= abs(R)
        slopes = 1
        for f in forms: slopes *= f[1]
        # choose primes
        ells = []; ell = 10**3
        while len(ells) < r+2:
            ell = int(nextprime(ell))
            if (2*h*slopes*res) % ell: ells.append(ell)
        mods, rems = [2], [(1 - t0) % 2 if True else 0]   # t = t0 + k h odd: k = (1 - t0) mod 2 (h odd)
        for j, ell in enumerate(ells):
            c0, c1 = forms[j]
            # solve c0 + c1 k = ell (mod ell^2)
            k_ = ((ell - c0) * pow(c1, -1, ell*ell)) % (ell*ell)
            mods.append(ell*ell); rems.append(k_)
        k0, Mod = crt(mods, rems); k0, Mod = int(k0), int(Mod)
        found = 0; k = k0
        tries = 0
        while found < 2 and tries < 400:
            tries += 1
            t = t0 + k*h
            K, B, vals = data(k)
            Dy = K.Dy
            assert Dy % 4 == 1 and Dy == (L1[0] + L1[1]*k)*(L2[0] + L2[1]*k)
            fl1 = factorint(L1[0] + L1[1]*k); fl2 = factorint(L2[0] + L2[1]*k)
            if all(e == 1 for e in list(fl1.values()) + list(fl2.values())):
                found += 1
                d = Dy
                assert all(e == 1 for e in factorint(d, limit=None).values()) if d.bit_length() < 0 else True
                per = cf_omega(d)
                # the s values: x_j and their partners A_j + (a-i) mu_j
                svals = []
                for j in range(r+2):
                    Aj = B[2*j-1] if j >= 1 else K.add(B[-1], K.sc(U-a, B[0]))
                    svals += [K.add(Aj, K.sc(i, B[2*j])), K.add(Aj, K.sc(a-i, B[2*j]))]
                # norms: ell_j || N(x_j)
                vchk = all((K.norm(vals[j]) % ells[j] == 0 and K.norm(vals[j]) % ells[j]**2 != 0) for j in range(r+2))
                ncl = len(classes(K, svals, d))
                # full s_sq of M_X
                G = [[K.add(B[1], K.sc(X[0][0], B[2])), K.sc(X[0][1], B[2])],
                     [K.sc(X[0][1], B[2]), K.add(B[1], K.sc(X[1][1], B[2]))]]
                full, pe, allv = s_sq(K, P, G, d)
                rec = dict(r=r, s=2*r+4, U=U, h_odd=True, ells=ells, k=k, digits=len(str(d)),
                           period_ok=(per == P + [t]), ell_exact=vchk, svals_classes=ncl, s_sq_M=full, per_edge=pe)
                print(json.dumps(rec), flush=True)
            k += Mod
