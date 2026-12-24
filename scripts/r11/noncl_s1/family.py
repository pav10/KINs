"""Family F: w >= 4, k = 2w^2+3, m = 2k = 4w^2+6, D = k^2+1 = 2(2w^4+6w^2+5), a=(1,1,0), b=(w^2+2, w^2-1, 2w).
D4 structure (Theorem N5) with J = { m/2 - y : y in +-b_i +- b_j }.  (i) sympy: for every pair y != y' the product
(D-y^2)(D-y'^2) has squarefree part of degree >= 3 (=> finitely many w with a class coincidence, Siegel), except the pair
(y,-y), y = 2w^2+1, where D - y^2 = 8w^2+9 (Pell).  (ii) exact class test for w <= W."""
import sys, itertools
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/matrix"))
import sympy as sp
from fractions import Fraction as F
from model import is_square, mul, alpha
w=sp.symbols('w')
b=[w**2+2,w**2-1,2*w]; D=sp.expand(2*sum(x**2 for x in b)); k=2*w**2+3
assert sp.expand(D-k**2-1)==0
ys=[]
for i,j in ((0,1),(1,2),(2,0)):
    for s1 in (1,-1):
        for s2 in (1,-1): ys.append(sp.expand(s1*b[i]+s2*b[j]))
assert len(set(ys))==12
bad=[]
for y1,y2 in itertools.combinations(ys,2):
    if sp.expand(y1+y2)==0: f=sp.expand(D-y1**2)          # same norm: classes equal iff D - y^2 is a square (or D*square: impossible, 0<D-y^2<D)
    else: f=sp.expand((D-y1**2)*(D-y2**2))
    sqf=sp.Integer(1)
    for fac,e in sp.factor_list(f)[1]:
        if e%2: sqf*=fac
    d=sp.degree(sqf,w) if sqf!=1 else 0
    if d<3: bad.append((y1,y2,sp.factor(f),d))
print('pairs with squarefree part of degree <3:',bad)
def sqfree(n):
    p=2
    while p*p<=n:
        if n%(p*p)==0: return False
        p+=1
    return True
W=int(sys.argv[1]) if len(sys.argv)>1 else 40
for wv in range(4,W+1):
    kv=2*wv*wv+3; m=2*kv; Dv=kv*kv+1; Dl=m*m+4
    bv=[wv*wv+2,wv*wv-1,2*wv]
    Y=sorted({s1*bv[i]+s2*bv[j] for i,j in ((0,1),(1,2),(2,0)) for s1 in (1,-1) for s2 in (1,-1)})
    reps=[]
    for y in Y:
        a=alpha(2*y,m)            # (2y + sqrt(Delta))/2 * eps  <->  1 + t eps, t = y + m/2
        if not any(is_square(*mul(a,r,Dl),Dl) for r in reps): reps.append(a)
    print(wv,m,Dv,'squarefree' if sqfree(Dv) else 'NOT squarefree','values',len(Y),'classes',len(reps),flush=True)
