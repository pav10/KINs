"""Checks for the s=1 self-adjoint model (R9-M).  Pure Python + Fractions (PARI only in check 6)."""
import random, itertools
from fractions import Fraction as F
from quat import LR, qmul, reps3
from model import alpha, is_square, mul
random.seed(1)
E3 = [(1,0,0),(0,1,0),(0,0,1)]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(r) for r in zip(*A)]
basis = {(l,lp): LR(E3[l],E3[lp]) for l in range(3) for lp in range(3)}
# 1. signed permutations, symmetric, traceless, orthogonal (Frobenius norm^2 = 4)
for (l,lp),M in basis.items():
    assert M == T(M) and sum(M[i][i] for i in range(4)) == 0
    assert all(sorted(map(abs,r)) == [0,0,0,1] for r in M)
    if l != lp: assert all(M[i][i] == 0 for i in range(4))
    for (k,kp),N in basis.items():
        ip = sum(M[i][j]*N[i][j] for i in range(4) for j in range(4))
        assert ip == (4 if (l,lp)==(k,kp) else 0)
print("1 ok: L_l R_l' orthogonal basis of Sym_0(4), signed permutations")
def Yof(Z): return [[sum(Z[l][lp]*basis[(l,lp)][i][j] for l in range(3) for lp in range(3)) for j in range(4)] for i in range(4)]
# 2. Y^2 scalar <=> rank Z <= 1
for _ in range(300):
    a = [random.randint(-5,5) for _ in range(3)]; b = [random.randint(-5,5) for _ in range(3)]
    Z = [[a[i]*b[j] for j in range(3)] for i in range(3)]
    Y = Yof(Z); Y2 = mm(Y,Y); n2 = sum(z*z for r in Z for z in r)
    assert Y2 == [[n2 if i==j else 0 for j in range(4)] for i in range(4)]
    assert Y == LR(a,b)
    c = [random.randint(-5,5) for _ in range(3)]; d = [random.randint(-5,5) for _ in range(3)]
    Z2 = [[a[i]*b[j]+c[i]*d[j] for j in range(3)] for i in range(3)]
    det2 = any(Z2[i][j]*Z2[k][l]-Z2[i][l]*Z2[k][j] for i in range(3) for k in range(3) for j in range(3) for l in range(3))
    Y2 = mm(Yof(Z2),Yof(Z2))
    scalar = all(Y2[i][j] == (Y2[0][0] if i==j else 0) for i in range(4) for j in range(4))
    assert scalar == (not det2)
print("2 ok: Y^2 scalar iff rank Z <= 1 (300 random rank-1 and rank-2 trials); Y = L_A R_B")
# 3. integrality / parity dictionary
for _ in range(300):
    Z = [[random.randint(-4,4) for _ in range(3)] for _ in range(3)]
    Y = Yof(Z)
    offeven = all(Y[i][j] % 2 == 0 for i in range(4) for j in range(4) if i != j)
    symmod2 = all((Z[i][j]-Z[j][i]) % 2 == 0 for i in range(3) for j in range(3))
    assert offeven == symmod2
    assert all((Y[i][i] - (Z[0][0]+Z[1][1]+Z[2][2])) % 2 == 0 for i in range(4))
    # diag formula y = H c
    c = [Z[0][0],Z[1][1],Z[2][2]]
    assert [Y[i][i] for i in range(4)] == [-(c[0]+c[1]+c[2]), -c[0]+c[1]+c[2], c[0]-c[1]+c[2], c[0]+c[1]-c[2]]
print("3 ok: off-diag(Y) even <=> Z = Z^T mod 2; diag(Y) = H c, c = diag Z, y_e = tr Z mod 2")
# 4. model check on the R1 extremal lattice of Q(sqrt 82): values from (A,B) = ((1,1,0),(6,1,2))
m, D = 18, 82
A, B = (1,1,0), (6,1,2)
Y = [[2*x for x in r] for r in LR(A,B)]
X = [[(Y[i][j] + (m if i==j else 0))//2 for j in range(4)] for i in range(4)]
assert mm(X,X) == [[sum(m*X[i][j] + (1 if i==j else 0) for _ in [0]) for j in range(4)] for i in range(4)]
ts = sorted(X[i][i] for i in range(4))
assert ts == [2,4,14,16], ts
# alpha_t = 1 + t eps, eps = 9 + sqrt82  ->  10-sqrt82 etc up to units: compare with R1 classes via norms
print("4 ok: D=82, X^2 = 18X + I, edge t-values", ts, "-> 1+t(9+sqrt82):", [(1+9*t, t) for t in ts])
# 5. E-structure: det V == |A|^2 mod squares; alpha formula
for (m, A, B) in [(18,(1,1,0),(6,1,2)), (21,(1,2,0),(3,4,8)), (43,(2,2,3),(6,8,3)), (9,(1,2,0),(3,2,2))]:
    Dl = m*m+4; g = 1 if m%2 else 2; Dk = Dl if m%2 else Dl//4
    assert (A[0]**2+A[1]**2+A[2]**2)*(B[0]**2+B[1]**2+B[2]**2) == Dk, (m,A,B)
    Y = [[g*x for x in r] for r in LR(A,B)]
    X = [[(Y[i][j] + (m if i==j else 0))//2 for j in range(4)] for i in range(4)]
    assert all((Y[i][j]+(m if i==j else 0)) % 2 == 0 for i in range(4) for j in range(4))
    assert mm(X,X) == [[m*X[i][j] + (1 if i==j else 0) for j in range(4)] for i in range(4)]
    # Gram over K of e_1, e_i:  B(e_a,e_b) = delta_ab + X_ab eps; eps = (m + sqrt Dl)/2 in sqrt(Dl)-basis
    eps = (F(m,2), F(1,2))
    def el(x): return (F(x),F(0))
    def add(p,q): return (p[0]+q[0], p[1]+q[1])
    H = lambda a,b: add(el(1 if a==b else 0), mul(el(X[a][b]), eps, Dl))
    det = add(mul(H(0,0),H(1,1),Dl), mul(el(-1), mul(H(0,1),H(0,1),Dl), Dl))
    d1 = A[0]**2+A[1]**2+A[2]**2
    assert is_square(*mul(det, el(d1), Dl), Dl), (m, A, B)
    for e in range(4):
        y = Y[e][e]
        assert alpha(y, m) == add(el(1), mul(el(X[e][e]), eps, Dl))
print("5 ok: det(V_{A,B}) = |A|^2 mod K^x2 (so E = K(sqrt(-|A|^2))); edge value = eps(y+sqrt Delta)/2")
# 6. D=43-type asymmetric example (m=43): diag not +-symmetric
Y = LR((2,2,3),(6,8,3)); print("6: m=43 diag", sorted(Y[i][i] for i in range(4)), "(no U: all A_l B_l != 0)")
