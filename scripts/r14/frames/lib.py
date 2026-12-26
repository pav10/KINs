"""Self-contained helpers: run fields y=[t;P,y], sail beta_i, run lattice, interior-pair lattice."""
import os, sys
ROOT = __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..")
for p in ("scripts/r11/edges", "scripts/r13/runs", "src"):
    sys.path.insert(0, os.path.join(ROOT, p))
from fractions import Fraction as F
from rqf import QF, same_square_class
from sympy import factorint

def matP(P):
    p, q, r, s = 1, 0, 0, 1
    for x in P: p, q, r, s = p*x+q, p, r*x+s, r
    return p, q, r, s          # [[h,g],[g,h2]]

def tvals(P):
    h, g, g2, h2 = matP(P); assert g == g2
    t0 = (-h2*pow(g, -1, h)) % h if h > 1 else 0
    return h, g, h2, t0

def yfield(P, t):
    """returns (D, y as QF, n0) with O = Z[y] (D squarefree assumed by caller)."""
    h, g, h2, t0 = tvals(P)
    assert (t*g + h2) % h == 0
    n0 = (t*g + h2)//h
    if t % 2:
        D = t*t + 4*n0; y = QF(D, F(t, 2), F(1, 2))
    else:
        D = t*t//4 + n0; y = QF(D, t//2, 1)
    return D, y, n0

def sqfree(D):
    return all(e == 1 for e in factorint(D).values())

def betas(P, t, y, nmax):
    D = y.D
    seq = [t] + list(P)
    cf = []
    while len(cf) < nmax + 2: cf += seq
    b = [QF(D, 1, 0), y]        # beta_{-1}, beta_0
    for i in range(1, nmax+1):
        b.append(b[-1]*cf[i] + b[-2])
    return b                    # b[i+1] = beta_i

def run_data(P, t, c=1):
    D, y, n0 = yfield(P, t)
    n = len(P)
    B = betas(P, t, y, 3*n + 6)
    beta = lambda i: B[i+1]
    al = lambda j: beta(2*j-1)
    mu = lambda j: beta(2*j)
    cc = QF(D, c, 0)
    G = [[al(1), cc*mu(1)], [cc*mu(1), al(2)]]
    det = G[0][0]*G[1][1] - G[0][1]*G[1][0]
    eps = beta(n)
    return dict(D=D, y=y, n0=n0, beta=beta, al=al, mu=mu, G=G, det=det, eps=eps)

def basisK(D):
    one = QF(D, 1, 0); z = QF(D, 0, 0)
    th = QF(D, F(1, 2), F(1, 2)) if D % 4 == 1 else QF(D, 0, 1)
    return [(one, z), (z, one), (th, z), (z, th)]

def transform(G, Fm):
    """Gram F^T G F, Fm 2x2 rational matrix (columns = new basis in old coords)."""
    D = G[0][0].D
    out = [[QF(D, 0, 0)]*2 for _ in range(2)]
    for i in range(2):
        for j in range(2):
            s = QF(D, 0, 0)
            for a in range(2):
                for b in range(2):
                    s = s + G[a][b]*F(Fm[a][i]*Fm[b][j])
            out[i][j] = s
    return out

def matmul(A, B):
    return [[sum(F(A[i][k])*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]

# ---- Q(rho) arithmetic, rho^2 = B*rho + 1 (B = b*c here c=1) ----
def qmul(x, y, B):
    (u1, v1), (u2, v2) = x, y
    return (F(u1*u2 + v1*v2), F(u1*v2 + v1*u2 + B*v1*v2))
def qinv(x, B):
    u, v = x; N = u*u + B*u*v - v*v      # N(u+v rho) = u^2 + uv Tr + v^2 N(rho), Tr=B, N=-1
    return (F(u + B*v, N), F(-v, N))      # conj = u + v(B - rho)
def coords_rr(x, B):
    """u + v rho in basis (rho, rho^2): 1 = rho^2 - B rho."""
    u, v = x
    return (F(v - u*B), F(u))
def multmat(x, B):
    """matrix (columns) of multiplication by x on basis (rho, rho^2)."""
    c1 = coords_rr(qmul(x, (0, 1), B), B)
    c2 = coords_rr(qmul(x, (1, B), B), B)   # rho^2 = 1 + B rho
    return [[c1[0], c2[0]], [c1[1], c2[1]]]

def zbasis(vecs):
    """Z-basis (2 columns, lower-triangular HNF) of the lattice spanned by rational 2-vectors."""
    from math import lcm, gcd
    den = 1
    for v in vecs:
        for x in v: den = lcm(den, F(x).denominator)
    rows = [[int(F(x)*den) for x in v] for v in vecs]
    def egcd(a, b):
        if b == 0: return (abs(a), (1 if a >= 0 else -1), 0)
        g, x, y = egcd(b, a % b); return g, y, x - (a//b)*y
    piv = [0, 0]; rest = []
    for r in rows:
        if r[0] == 0: rest.append(r); continue
        if piv[0] == 0: piv = r[:]; continue
        g, x, y = egcd(piv[0], r[0])
        a1, a2 = piv[0]//g, r[0]//g
        newp = [x*piv[k] + y*r[k] for k in range(2)]
        rest.append([a1*r[k] - a2*piv[k] for k in range(2)])
        piv = newp
    g2 = 0
    for r in rest:
        assert r[0] == 0; g2 = gcd(g2, r[1])
    assert piv[0] != 0 and g2 != 0
    return [[F(piv[0], den), F(0)], [F(piv[1], den), F(g2, den)]]

def interior_lattice(G, B, i, ip, m):
    """M~ : Q~(x) = B(x, delta x), delta = 1 + i rho, lattice Z[rho] + Z[rho] z2, z2 = m rho/(1+i rho).
    requires (1+i rho)(1+ip rho) = (m rho)^2."""
    d = (F(1), F(i))
    assert qmul(d, (1, ip), B) == qmul((0, m), (0, m), B)
    z2 = qmul((0, m), qinv(d, B), B)
    gens = [coords_rr((1, 0), B), coords_rr((0, 1), B), coords_rr(z2, B), coords_rr(qmul(z2, (0, 1), B), B)]
    Fm = zbasis(gens)
    Dl = multmat(d, B)
    GD = [[sum((G[a][k]*Dl[k][b] for k in range(2)), QF(G[0][0].D, 0, 0)) for b in range(2)] for a in range(2)]
    assert GD[0][1] == GD[1][0]
    return transform(GD, Fm), Fm
