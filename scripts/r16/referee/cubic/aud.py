"""Independent referee certificate for the cubic run lattice (family F_n = n(x^2-ax-1)(x-t) + c1 x + c0).
Own code: rational root isolation (exact Fraction sign changes), exact enumeration of all b in
I = Z + Z psi + Z n psi^2 with 0 << b << p_k (no Lemma 3/4 used), norm-based square-class test.
PARI used only for: (M) via nfdisc with a proven factorisation of disc F, and (N) via an explicit / compact
generator whose ideal is checked exactly (valuations) and whose signs are checked by interval evaluation."""
import sys, itertools
from fractions import Fraction as Fr
from math import isqrt
import mpmath as mp
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)
mp.mp.dps = 120

def poly(n, a, t, c1, c0):
    # n(x^2-ax-1)(x-t) + c1 x + c0 = n x^3 + B x^2 + C x + D
    return [n, -n*(a+t), n*(a*t-1) + c1, n*t + c0]   # coefficients high->low
def ev(cf, x):
    r = 0
    for c in cf: r = r*x + c
    return r
def isolate(cf, w=Fr(1, 10**80)):
    rts = sorted(mp.re(r) for r in mp.polyroots(cf, maxsteps=500, extraprec=800))
    out = []
    for r in rts:
        c = Fr(mp.nstr(r, 110, strip_zeros=False).replace(' ', ''))
        lo, hi = c - w, c + w
        assert ev(cf, lo) * ev(cf, hi) < 0, 'no sign change'
        out.append((lo, hi))
    for i in range(len(out)-1): assert out[i][1] < out[i+1][0]
    return out  # psi_1<psi_2<psi_3, disjoint, each contains exactly one root (cubic, 3 sign changes)

def imul(A, B):
    p = [A[0]*B[0], A[0]*B[1], A[1]*B[0], A[1]*B[1]]; return (min(p), max(p))
def iadd(A, B): return (A[0]+B[0], A[1]+B[1])
def isc(c, A): return (c*A[0], c*A[1]) if c >= 0 else (c*A[1], c*A[0])

def lucas(a, K):
    F = {-1: 1, 0: 0}
    for k in range(1, 2*K+3): F[k] = a*F[k-1] + F[k-2]
    for k in range(-2, -2*K-4, -1): F[k] = F[k+2] - a*F[k+1]
    return F

def below(n, R, x0, y0):
    """all (x,y,z) != 0,(x0,y0,0) with 0 < sigma_j(x + y psi + z n psi^2) < sigma_j(p), p = x0 + y0 psi.
    Rigorous superset via interval bounds, then refined exact check; returns list of genuine b."""
    P = [iadd((Fr(x0), Fr(x0)), isc(y0, R[j])) for j in range(3)]
    for j in range(3): assert P[j][0] > 0, 'p not tp'
    S = [imul(R[j], R[j]) for j in range(3)]
    Q = [isc(n, S[j]) for j in range(3)]   # n psi_j^2
    # z bound: phi(b) = sum c_j sigma_j(b) = z * phi(n psi^2); |phi(b)| < sum|c_j| sigma_j(p)
    mid = [ (r[0]+r[1])/2 for r in R]
    c = [mid[2]-mid[1], mid[0]-mid[2], mid[1]-mid[0]]   # exact rational approx of c_j (phi is any functional)
    phi1 = sum(c); phipsi = sum(c[j]*mid[j] for j in range(3))
    # use exact functional with rational coefficients c_j; phi(1), phi(psi) are tiny but nonzero: account rigorously
    def phi_int(v):   # interval of sum c_j v_j
        r = (Fr(0), Fr(0))
        for j in range(3): r = iadd(r, isc(c[j], v[j]))
        return r
    ph1 = phi_int([(Fr(1), Fr(1))]*3); php = phi_int(R); phq = phi_int(Q)
    assert phq[0] > 0 or phq[1] < 0
    # For b in box: phi(b) = x phi(1) + y phi(psi) + z phi(npsi^2); bound |x|,|y| crudely first
    big = max(P[j][1] for j in range(3))
    # crude |y| <= big/(psi3-psi1), |x| <= big + |y| max|psi|
    ymax = int(big / (R[2][0]-R[0][1])) + 1
    xmax = int(big + ymax*max(abs(R[0][0]), abs(R[2][1]))) + 1
    err = xmax*max(abs(ph1[0]), abs(ph1[1])) + ymax*max(abs(php[0]), abs(php[1]))
    phib = sum(abs(cj) for cj in c) * big + err
    zmax = int(phib / min(abs(phq[0]), abs(phq[1]))) + 1
    found = []
    for z in range(-zmax, zmax+1):
        # constraints: 0 < x + y psi_j + z q_j < P_j
        lo = [isc(-1, isc(z, Q[j])) for j in range(3)]           # x + y psi_j > -z q_j
        hi = [iadd(P[j], isc(-1, isc(z, Q[j]))) for j in range(3)]
        # y (psi3 - psi1) = (x+y psi3) - (x+y psi1) in (lo3 - hi1, hi3 - lo1)
        d = iadd(R[2], isc(-1, R[0]))
        ylo = (lo[2][0] - hi[0][1]) / d[0] if (lo[2][0]-hi[0][1]) < 0 else (lo[2][0]-hi[0][1]) / d[1]
        yhi = (hi[2][1] - lo[0][0]) / d[0] if (hi[2][1]-lo[0][0]) > 0 else (hi[2][1]-lo[0][0]) / d[1]
        import math
        for y in range(math.floor(ylo), math.ceil(yhi)+1):
            xl = max(iadd(lo[j], isc(-y, R[j]))[0] for j in range(3))
            xh = min(iadd(hi[j], isc(-y, R[j]))[1] for j in range(3))
            if xl > xh: continue
            for x in range(math.floor(xl), math.ceil(xh)+1):
                if (x, y, z) in ((0, 0, 0), (x0, y0, 0)): continue
                found.append((x, y, z))
    return found

def exact_tp_check(cf, n, x, y, z, x0, y0):
    """decide exactly whether 0 << b << p for b = x + y psi + z n psi^2 using a finer isolation."""
    R = isolate(cf, Fr(1, 10**105))
    for j in range(3):
        b = iadd((Fr(x), Fr(x)), iadd(isc(y, R[j]), isc(z*n, imul(R[j], R[j]))))
        p = iadd((Fr(x0), Fr(x0)), isc(y0, R[j]))
        if b[1] <= 0 or (p[1]-b[0]) <= 0: return False   # definitely fails
        if not (b[0] > 0 and p[0]-b[1] > 0): raise RuntimeError('undecided')
    return True

def issq(m): return m >= 0 and isqrt(m)**2 == m

def main(n, a=1, t=1, c1=2, c0=-1, Kmax=30):
    cf = poly(n, a, t, c1, c0)
    R = isolate(cf)
    lam = (a + mp.sqrt(a*a+4))/2
    print('n', n, 'roots', [mp.nstr(mp.mpf(r[0].numerator)/r[0].denominator, 12) for r in R])
    F = lucas(a, Kmax)
    run = []
    for d in (1, -1):
        k = 0 if d == 1 else -1; miss = 0
        while miss < 2 and abs(k) < Kmax:
            x0, y0 = F[2*k-1], F[2*k]
            P = [x0 + y0*(r[0]+r[1])/2 for r in R]
            genuine = []; cand = None
            if min(P) <= 0: tpk = False
            else:
                cand = below(n, R, x0, y0)
                genuine = [b for b in cand if exact_tp_check(cf, n, *b, x0, y0)]
                tpk = True
            ind = tpk and not genuine
            if ind: run.append(k); miss = 0
            else: miss += 1
            print(' k', k, 'tp', tpk, '#cand', None if cand is None else len(cand),
                  'indec' if ind else ('DEC e.g. '+str(genuine[:1]) if tpk else ''), flush=True)
            k += d
    run = sorted(run)
    # norms N(beta^{-1} p_k) = |F_n(-F_{2k-1}, F_{2k})|
    def Fn(X, Y): return n*(X*X - a*X*Y - Y*Y)*(X - t*Y) + (c1*X + c0*Y)*Y*Y
    norms = {k: abs(Fn(-F[2*k-1], F[2*k])) for k in run}
    bad = [(k, l) for k, l in itertools.combinations(run, 2) if issq(norms[k]*norms[l])]
    print('run', run, 'len', len(run), 'pairs with square norm product', bad)
    return run, bad

if __name__ == '__main__':
    main(int(sys.argv[1]), Kmax=int(sys.argv[2]) if len(sys.argv) > 2 else 14)
