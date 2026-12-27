# Numerical cross-check of Theorem T (tiling) on K_a: random totally positive beta in O; find g = eta1^i eta2^j with
# g^{-1} beta in cone(U00) or cone(D00) (exact rational solve in Z[rho]-coordinates). Reports failures.
import sys, random
from fractions import Fraction as Fr
import numpy as np
a=int(sys.argv[1]); random.seed(1)
def mul(p,q):
    r=[0]*5
    for i in range(3):
        for j in range(3): r[i+j]+=p[i]*q[j]
    for k in (4,3):
        c=r[k]; r[k]=0; r[k-1]+=a*c; r[k-2]+=(a+3)*c; r[k-3]+=c
    return r[:3]
roots=np.roots([1,-a,-(a+3),-1]).real
def emb(p): return np.array([p[0]+p[1]*t+p[2]*t*t for t in roots])
rinv=[-(a+3),-a,1]; r1inv=[2,a+1,-1]
e1=mul([0,1,0],[0,1,0]); e2=mul([1,1,0],[1,1,0]); e1i=mul(rinv,rinv); e2i=mul(r1inv,r1inv)
assert mul(e1,e1i)==[1,0,0] and mul(e2,e2i)==[1,0,0]
def pw(e,ei,k):
    o=[1,0,0]
    for _ in range(abs(k)): o=mul(o,e if k>0 else ei)
    return o
def solve3(V,b):
    M=[[Fr(V[j][i]) for j in range(3)]+[Fr(b[i])] for i in range(3)]
    for c in range(3):
        piv=next(r for r in range(c,3) if M[r][c]!=0); M[c],M[piv]=M[piv],M[c]
        for r in range(3):
            if r!=c and M[r][c]!=0:
                f=M[r][c]/M[c][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    return [M[i][3]/M[i][i] for i in range(3)]
U00=[[1,0,0],e1,e2]; D00=[e1,mul(e1,e2),e2]
L=np.array([[np.log(abs(t)) for t in emb(e1)],[np.log(abs(t)) for t in emb(e2)]])
fails=0; N=int(sys.argv[2])
for _ in range(N):
    while True:
        p=[random.randint(-60,60) for _ in range(3)]
        if all(emb(p)>0): break
    # candidate (i,j) near the log position, then search neighbours
    y=np.log(emb(p)); y=y-y.mean()
    ij=np.linalg.lstsq(L.T,y,rcond=None)[0]
    found=False
    for di in range(-2,3):
        for dj in range(-2,3):
            i=int(np.floor(ij[0]))+di; j=int(np.floor(ij[1]))+dj
            gi=mul(pw(e1,e1i,-i),pw(e2,e2i,-j)); q=mul(gi,p)
            for tri in (U00,D00):
                t=solve3(tri,q)
                if all(x>=0 for x in t): found=True
    fails+= not found
print("a",a,"tested",N,"failures",fails)
