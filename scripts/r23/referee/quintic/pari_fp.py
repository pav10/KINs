# exact Fincke-Pohst: all integer vectors c != 0 (up to sign: returns both signs collapsed? -> returns c with first nonzero >0) with c^T G c <= B
from fractions import Fraction as Fr
import math
def fp_enum(G,B):
    n=len(G)
    # LDL^T (Cholesky without sqrt), exact
    q=[[Fr(0)]*n for _ in range(n)]
    A=[row[:] for row in G]
    for i in range(n):
        q[i][i]=A[i][i]
        for j in range(i+1,n): q[i][j]=A[i][j]/A[i][i]
        for j in range(i+1,n):
            for l in range(j,n):
                A[j][l]-=q[i][j]*q[i][l]*q[i][i]
                if l!=j: A[l][j]=A[j][l]
    assert all(q[i][i]>0 for i in range(n))
    out=[]; c=[0]*n
    def isqrt_floor(fr):  # floor(sqrt(fr)) for Fraction>=0
        if fr<0: return -1
        s=math.isqrt(fr.numerator//fr.denominator)
        while Fr((s+1)**2)<=fr: s+=1
        while Fr(s*s)>fr: s-=1
        return s
    def rec(i,rem):
        cen=-sum(q[i][j]*c[j] for j in range(i+1,n))
        # need q_ii (c_i - cen)^2 <= rem
        r2=rem/q[i][i]
        # c_i in [cen - sqrt(r2), cen + sqrt(r2)], exact: test each integer in a safe range
        s=isqrt_floor(r2)+1
        lo=math.floor(cen)-s; hi=math.ceil(cen)+s
        for ci in range(lo,hi+1):
            t=q[i][i]*(ci-cen)**2
            if t<=rem:
                c[i]=ci
                if i==0: out.append(c[:])
                else: rec(i-1,rem-t)
        c[i]=0
    rec(n-1,B)
    return [w for w in out if any(w)]
