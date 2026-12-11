"""Verification for report.md: family b = 2a+3 of Thomas's family x(x-a)(x-b)-1.
usage: python3 verify.py sym | index AMAX | mt AMIN AMAX [BOXMAX] [SAILSMAX] | density XMAX"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.environ.setdefault("SAILS_PATH", os.environ.get("SAILS_PATH", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "sails")))
mode = sys.argv[1]
Q = lambda a: a*a + 3*a + 3
R = lambda a: 4*a*a + 12*a - 15
if mode == "sym":
    from sympy import symbols, expand
    a, y = symbols("a y")
    b = 2*a + 3
    x = y + a + 1
    lhs = expand(x*(x - a)*(x - b) - 1)
    rhs = expand(y**3 - Q(a)*y - Q(a))
    print("translate identity:", expand(lhs - rhs) == 0)
    print("R - 4Q = ", expand(R(a) - 4*Q(a)))
    from sympy import discriminant
    print("disc(y^3-Qy-Q) - Q^2 R =", expand(discriminant(y**3 - Q(a)*y - Q(a), y) - Q(a)**2*R(a)))
elif mode == "index":
    import cypari2; pari = cypari2.Pari(); pari.allocatemem(10**9, silent=True)
    A = int(sys.argv[2]); n_sf = n_idx1 = 0; bad = []
    for a in range(3, A + 1):
        pol = pari(f"y^3 - {Q(a)}*y - {Q(a)}")
        sf = bool(pari.issquarefree(Q(a))) and bool(pari.issquarefree(R(a)))
        idx = int(pari.sqrtint(pari.poldisc(pol) // pari.nfdisc(pol)))
        n_sf += sf; n_idx1 += (idx == 1)
        if sf and idx != 1: bad.append(a)            # would refute Lemma 2
        if idx > 1:                                   # converse (EMPIRICAL): which p divide the index
            for p in [int(p) for p in pari.factor(idx)[0]]:
                if not (Q(a) % (p*p) == 0 or R(a) % (p*p) == 0): bad.append(("conv", a, p))
    print(f"a in [3,{A}]: Q,R squarefree: {n_sf}; index 1: {n_idx1}; violations: {bad}")
elif mode == "mt":
    import r7_cubic as R7
    pari = R7.pari
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    boxmax = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    smax = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    for a in range(lo, hi + 1):
        t0 = time.time(); b = 2*a + 3
        c = R7.thomas(a, b); pol = pari.Pol(list(reversed(c)))
        nf = pari.nfinit(pol); idx = abs(int(nf[3]))
        if idx != 1:
            print(a, "index", idx, "(skipped)"); continue
        O = R7.Order(pol, list(pari.nfbasis(pol)))
        rho = pari.Mod(pari("x"), pol)
        alpha = 1 + (a - 1)*(b - rho)
        m, _ = O.min_trace(alpha, t0=a + 1)
        out = dict(a=a, b=b, sqf=bool(pari.issquarefree(Q(a))) and bool(pari.issquarefree(R(a))), m_alpha=m)
        if a <= boxmax:
            out["box_indec"] = R7.box_indecomposable(O, alpha)[0]
        if a <= smax:
            fd = R7.field_data(c, label=f"t{a}"); out.update(t_sails=fd["t"], iota=fd["iota"])
        out["sec"] = round(time.time() - t0, 1); print(out, flush=True)
elif mode == "density":
    X = int(sys.argv[2])
    import numpy as np
    good = np.ones(X + 1, dtype=bool); good[:3] = False
    a = np.arange(X + 1, dtype=object)
    # sieve p^2 | Q(a) or R(a) for p <= 2X+3 via roots mod p^2 (brute force roots mod p, Hensel-free: test residues)
    import cypari2; pari = cypari2.Pari(); pari.allocatemem(10**9, silent=True)
    for p in [int(p) for p in pari.primes(int(pari.primepi(2*X + 3)))]:
        if p < 5: continue
        pp = p*p
        for g in ("a^2+3*a+3", "4*a^2+12*a-15"):
            for r in pari.polrootsmod(pari(g), p):
                r = int(pari.lift(r))
                if True:   # p>=5 does not divide disc(Q)=-3, disc(R)=384: simple roots; Hensel-lift the simple root r mod p to mod p^2
                    G = pari(g); v = int(pari.subst(G, "a", r)); d = int(pari.subst(pari.deriv(G), "a", r))
                    r = (r - v * pow(d, -1, pp)) % pp
                good[r::pp] = False
    n = int(good.sum()); print(f"X={X}: #a<=X with Q(a),R(a) squarefree = {n}  ({n/X:.4f})")
