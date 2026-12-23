import sys, os
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
# quaternion as tuple (r,i,j,k)
def qm(a,b):
    a0,a1,a2,a3=a; b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0)
def conj(a): return (a[0],-a[1],-a[2],-a[3])
def nrd(a): return sum(x*x for x in a)
def inv(a):
    n=nrd(a); return tuple(F(x)/n for x in conj(a))
h=F(1,2)
BAS=[(-h,h,h,h),(1,0,0,0),(-h,h,-h,-h),(-h,-h,h,-h)]   # e0..e3 for Gram LAT['D4']
def tovec(c): return tuple(sum(c[j]*BAS[j][r] for j in range(4)) for r in range(4))
def solve(Mt,b):
    n=4; M=[list(map(F,Mt[i]))+[F(b[i])] for i in range(n)]
    for c in range(n):
        p=next(r for r in range(c,n) if M[r][c]!=0); M[c],M[p]=M[p],M[c]
        for r in range(n):
            if r!=c and M[r][c]!=0:
                f=M[r][c]/M[c][c]; M[r]=[M[r][k]-f*M[c][k] for k in range(n+1)]
    return [M[i][n]/M[i][i] for i in range(n)]
BT=[[BAS[j][r] for j in range(4)] for r in range(4)]
def tocoord(q): return solve(BT,q)
def Xquat(X):
    """X matrix (columns = images of e_j in e-coords) -> function on quaternions (real-linear)"""
    imgs=[tovec([X[i][j] for i in range(4)]) for j in range(4)]
    def f(q):
        c=tocoord(q); return tuple(sum(c[j]*imgs[j][r] for j in range(4)) for r in range(4))
    return f
def decompose(X):
    f=Xquat(X); P=f((1,0,0,0)); Pi=inv(P)
    # R(x)=f(x)P^{-1}; if orientation preserving L_A R_B: R(x)=A x A^{-1}
    R=[qm(f(e),Pi) for e in [(0,1,0,0),(0,0,1,0),(0,0,0,1)]]
    return P,R
