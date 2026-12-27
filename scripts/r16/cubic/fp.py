from fractions import Fraction as F
from math import isqrt, floor, ceil
def _isqrt_frac_floor(q):
    # floor(sqrt(q)) for q>=0 Fraction
    if q<=0: return 0
    n,d=q.numerator,q.denominator
    r=isqrt(n*d)//d
    while (r+1)*(r+1)*d<=n: r+=1
    while r*r*d>n: r-=1
    return r
def fincke_pohst(G,B):
    """all nonzero x in Z^n (one of ±x) with x^T G x <= B; G positive definite rational (list of lists)."""
    n=len(G); G=[[F(x) for x in r] for r in G]; B=F(B)
    # Cholesky-type: q_ii, q_ij
    q=[[F(0)]*n for _ in range(n)]
    A=[r[:] for r in G]
    for i in range(n):
        q[i][i]=A[i][i]
        for j in range(i+1,n): q[i][j]=A[i][j]/A[i][i]
        for k in range(i+1,n):
            for l in range(k,n):
                A[k][l]-=q[i][k]*q[i][l]*q[i][i]*(1)
                if l!=k: pass
        # symmetric update
        for k in range(i+1,n):
            for l in range(i+1,n):
                if l<k: A[k][l]=A[l][k]
    out=[]
    x=[0]*n
    def rec(i,rem):
        # center
        c=-sum(q[i][j]*x[j] for j in range(i+1,n))
        # (x_i - c)^2 q_ii <= rem
        t=rem/q[i][i]
        # range of x_i: c - sqrt(t) <= x_i <= c + sqrt(t)
        lo=ceil(c-F(_isqrt_frac_floor(t)+1)); hi=floor(c+F(_isqrt_frac_floor(t)+1))
        for xi in range(lo,hi+1):
            d=(xi-c)**2*q[i][i]
            if d<=rem:
                x[i]=xi
                if i==0:
                    if any(x): out.append(x[:])
                else: rec(i-1,rem-d)
        x[i]=0
    rec(n-1,B)
    # keep one of ±
    seen=set(); res=[]
    for v in out:
        t=tuple(v); m=tuple(-a for a in v)
        if m in seen: continue
        seen.add(t); res.append(v)
    return res
if __name__=='__main__':
    print(fincke_pohst([[2,1],[1,2]],2))
