import os as _os
"""Lemma tests for Theorem A (proofs.txt).  Family P = (2, 1^{2r+1}, 2) (R13 vertex run lattice, a=b=c=1, flanks 2).
Checks, exactly, for each r (3 ∤ r):
 (L1) N(x)(k) for the r+3 run values x (sail points (0,1), (j,0) j=1..r+1, (r+1,1)) is an integer linear form a k + b with
      a = A(x) A(xbar) (A = y-coefficient), gcd(a, b) = 1, 1 <= a <= h^2, |b| <= 2 h^2;
 (L2) L1, L2 likewise: slopes h2'^2, h1^2, |const| <= 2h^2;
 (L3) every condition pair (N_j,N_l) j<l non-mirror, (L1,N_j),(L2,N_j) for x_j not self-mirror, has nonzero resultant.
 Then (E) the smallest k >= 1 (t odd) with D squarefree (PARI) and all norm conditions non-square: gives log D / s.
Outcome meaning: a failure of L1-L3 would break the proof of Theorem A; (E) is EMPIRICAL (size of the smallest admissible k)."""
import sys, os, math
sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..")+"/"+'scripts/r14/frames')
from lib import tvals, yfield, betas, QF
from math import gcd, isqrt
import cypari2; pari = cypari2.Pari()
def P_of(r): return [2] + [1]*(2*r+1) + [2]
def sq(n): return n >= 0 and isqrt(n)**2 == n
def points(P, t):
    D, y, n0 = yfield(P, t); n = len(P); B = betas(P, t, y, n+2)
    beta = lambda i: B[i+1]; al = lambda j: beta(2*j-1); mu = lambda j: beta(2*j)
    r = (n-3)//2
    pts = [al(0) + mu(0)] + [al(j) for j in range(1, r+2)] + [al(r+1) + mu(r+1)]
    return D, y, pts
def ycoef(x, y):
    # x = u + v*y ; y = (t + sqrtD)/2 or t/2+sqrt(D) ; v = x.b / y.b
    return x.b / y.b
def forms(r):
    P = P_of(r); h, g, h2, t0 = tvals(P)
    ks = [k for k in range(1, 6) if (t0 + k*h) % 2 == 1][:2]
    vals = []
    for k in ks:
        D, y, pts = points(P, t0 + k*h); vals.append((k, D, y, pts))
    (k1, D1, y1, p1), (k2, D2, y2, p2) = vals
    out = []
    for x1, x2 in zip(p1, p2):
        N1, N2 = int(x1.norm()), int(x2.norm())
        a = (N2 - N1)//(k2 - k1); b = N1 - a*k1
        assert a*(k2-k1) == N2 - N1
        out.append((a, b, int(ycoef(x1, y1))))
    return P, h, g, h2, t0, out
for r in [x for x in range(1, 40) if x % 3]:
    P, h, g, h2, t0, out = forms(r)
    m = len(out)          # r+3 ; mirror of index i is m-1-i
    A = [o[2] for o in out]
    for i, (a, b, Ai) in enumerate(out):
        assert a == A[i]*A[m-1-i], (r, i)
        assert gcd(a, b) == 1 and 1 <= a <= h*h and abs(b) <= 2*h*h, (r, i, a, b)
    h1 = gcd(h, g-1); h2p = gcd(h, g+1); assert h1*h2p == h
    def Lf(sgn, hh):  # (h t + 2g -+ 2)/hh^2 with t = t0 + k h
        return (h*h//(hh*hh), (h*t0 + 2*g + sgn*2)//(hh*hh))
    assert (h*t0 + 2*g - 2) % (h1*h1) == 0 and (h*t0 + 2*g + 2) % (h2p*h2p) == 0
    L1, L2 = Lf(-1, h1), Lf(+1, h2p)
    for (a, b) in (L1, L2): assert abs(b) <= 2*h*h
    res = lambda f1, f2: f1[0]*f2[1] - f2[0]*f1[1]
    conds = []
    for i in range(m):
        for j in range(i+1, m):
            if j != m-1-i: conds.append((out[i][:2], out[j][:2]))
        if i != m-1-i:
            conds += [(L1, out[i][:2]), (L2, out[i][:2])]
    assert all(res(f1, f2) != 0 for f1, f2 in conds)
    # mirror pairs: same form (Lemma 3)
    for i in range(m): assert out[i][:2] == out[m-1-i][:2]
    line = dict(r=r, s=2*r+4, h_digits=len(str(h)), conditions=len(conds))
    if r <= 14:
        for k in range(1, 400):
            t = t0 + k*h
            if t % 2 == 0: continue
            ok = all(not sq((f1[0]*k+f1[1])*(f2[0]*k+f2[1])) for f1, f2 in conds)
            if not ok: continue
            D = t*t + 4*((t*g + h2)//h)
            if not pari.issquarefree(D): continue
            line.update(k_min=k, D_digits=len(str(D)), s_over_lnD=round((2*r+4)/math.log(D), 4),
                        S_lower=r+3, Slow_over_lnD=round((r+3)/math.log(D), 4))
            break
    print(line, flush=True)
print("L1-L3 OK")
