"""Independent referee arithmetic: Z[y], y^2 = t*y + n0.  Elements = (x0, x1) integers (or Fractions)."""
from fractions import Fraction as Fr
from math import isqrt
import random

def cont(seq):
    """continuant K(seq)"""
    a, b = 1, 0   # K(empty)=1, K(-1)=0
    for x in seq:
        a, b = x*a + b, a
    return a

def matP(P):
    # product of [[x,1],[1,0]]
    M = [[1, 0], [0, 1]]
    for x in P:
        M = [[M[0][0]*x + M[0][1], M[0][0]], [M[1][0]*x + M[1][1], M[1][0]]]
    return M

class Fld:
    def __init__(self, t, n0):
        self.t, self.n0 = t, n0
        self.Dy = t*t + 4*n0          # disc of Z[y]
    def mul(self, x, z):
        a, b = x; c, d = z
        # (a+by)(c+dy) = ac + (ad+bc) y + bd (t y + n0)
        return (a*c + b*d*self.n0, a*d + b*c + b*d*self.t)
    def add(self, x, z): return (x[0]+z[0], x[1]+z[1])
    def sc(self, k, x): return (k*x[0], k*x[1])
    def conj(self, x):  # y' = t - y
        return (x[0] + x[1]*self.t, -x[1])
    def norm(self, x):
        a, b = x
        return a*a + self.t*a*b - self.n0*b*b
    def tr(self, x): return 2*x[0] + self.t*x[1]
    def sign(self, x, conj=False):
        A = 2*x[0] + x[1]*self.t; B = -x[1] if conj else x[1]
        # sign of A + B sqrt(Dy)
        if A >= 0 and B >= 0: return 0 if (A == 0 and B == 0) else 1
        if A <= 0 and B <= 0: return -1
        lhs, rhs = A*A, B*B*self.Dy
        if A > 0: return 1 if lhs > rhs else (-1 if lhs < rhs else 0)
        return 1 if rhs > lhs else (-1 if rhs < lhs else 0)
    def tp(self, x): return self.sign(x) > 0 and self.sign(x, True) > 0

def field_of(P, t):
    M = matP(P); h, g, g2, h2 = M[0][0], M[0][1], M[1][0], M[1][1]
    assert (t*g + h2) % h == 0, "t not admissible"
    return Fld(t, (t*g + h2)//h), (h, g, g2, h2)

def t0_of(P):
    M = matP(P); h, g, h2 = M[0][0], M[0][1], M[1][1]
    return (-h2*pow(g, -1, h)) % h if h > 1 else 0

def betas(K, P, nmax):
    """beta_{-1..nmax} using pq sequence P_1..P_n, t, P_1.. ; returns dict"""
    seq = list(P) + [K.t]
    B = {-1: (1, 0), 0: (0, 1)}
    for i in range(1, nmax+1):
        a = seq[(i-1) % len(seq)]
        B[i] = K.add(K.sc(a, B[i-1]), B[i-2])
    return B

def is_rat_square(q):
    q = Fr(q)
    if q < 0: return False
    n, d = q.numerator, q.denominator
    return isqrt(n)**2 == n and isqrt(d)**2 == d

def is_K_square(K, g, d_sqfree):
    """g in K given as (x0,x1) rationals wrt y; d_sqfree = squarefree kernel of Dy (K=Q(sqrt d))."""
    g = (Fr(g[0]), Fr(g[1]))
    if g == (0, 0): return True
    if g[1] == 0:
        q = g[0]
        return is_rat_square(q) or is_rat_square(q/d_sqfree)
    Ng = g[0]**2 + K.t*g[0]*g[1] - K.n0*g[1]**2
    if not is_rat_square(Ng): return False
    m = Fr(isqrt(Ng.numerator), isqrt(Ng.denominator))
    Tg = 2*g[0] + K.t*g[1]
    for n in (m, -m):
        if is_rat_square(Tg + 2*n) and Tg + 2*n != 0:
            return True
    return False
