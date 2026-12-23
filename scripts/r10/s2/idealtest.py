"""Compare, per X1: (a) exists C (C^T C = N1, C X1 C^-1 integral)  vs  (b) n R0 = b^2, b invertible R0-ideal,
R0 = Z[theta], theta = (X1 - x1)/g, n = 1 + k xi (u - xi), xi = x1 + g theta."""
import sys; sys.path.insert(0,'.')
from model2 import field, X1_iter, matmul, solutions_C
from math import gcd, isqrt

def C_exists(X,N1):
    for C in solutions_C(N1):
        dC=C[0][0]*C[1][1]-C[0][1]*C[1][0]
        if dC==0: continue
        adj=[[C[1][1],-C[0][1]],[-C[1][0],C[0][0]]]
        Wn=matmul(matmul(C,X),adj)
        if all(Wn[i][j]%dC==0 for i in range(2) for j in range(2)): return True
    return False

class Order:
    # Z[theta], theta^2 = t theta + m ; elements (x,y) = x + y theta
    def __init__(s,t,m): s.t,s.m=t,m
    def mul(s,p,q):
        a,b=p; c,d=q
        return (a*c+b*d*s.m, a*d+b*c+b*d*s.t)
def hnf2(vecs):
    # Z-span of 2-vectors -> HNF basis [(a,b),(0,d)] rows; use lattice reduction via gcd
    import itertools
    M=[list(v) for v in vecs if v!=(0,0)]
    # column 0 gcd
    from functools import reduce
    rows=M
    # simple: compute basis via repeated euclid on first coord
    while True:
        nz=[r for r in rows if r[0]!=0]
        if len(nz)<=1: break
        nz.sort(key=lambda r:abs(r[0]))
        p=nz[0]
        new=[p]
        for r in rows:
            if r is p: continue
            q=r[0]//p[0]
            new.append([r[0]-q*p[0], r[1]-q*p[1]])
        rows=new
    piv=[r for r in rows if r[0]!=0]
    rest=[r[1] for r in rows if r[0]==0]
    g=0
    for x in rest: g=gcd(g,x)
    if not piv: return None
    p=piv[0]
    if p[0]<0: p=[-p[0],-p[1]]
    if g: p=[p[0], p[1]%g]
    return (p[0],p[1],g)
def ideal_eq(O,gens1,gens2):
    return hnf2(gens1)==hnf2(gens2)
def ideal_crit(X,N1,u,k):
    x1,a,x2=X[0][0],X[0][1],X[1][1]
    g=gcd(abs(a),abs(x2-x1))
    t=(x2-x1)//g; m=(a//g)**2
    O=Order(t,m)
    # xi = x1 + g theta ; n = 1 + k xi(u-xi)
    xi=(x1,g); uxi=(u-x1,-g)
    p=O.mul(xi,uxi); n=(1+k*p[0],k*p[1])
    Nn=n[0]**2+n[0]*n[1]*t-m*n[1]**2
    c=isqrt(Nn)
    if c*c!=Nn: return False
    nR=[n,O.mul(n,(0,1))]
    # enumerate sublattices of index c of Z^2 (coords x,y) in HNF: basis (A,B),(0,Dd) with A*Dd=c, 0<=B<Dd ... use rows (A,0)?:
    for A in range(1,c+1):
        if c%A: continue
        Dd=c//A
        for B in range(Dd):
            b1=(A,B); b2=(0,Dd)   # lattice spanned by x-y coords vectors
            # theta-stability
            ok=True
            for v in (b1,b2):
                w=O.mul(v,(0,1))
                # w in lattice? solve w = s b1 + r b2
                if w[0]%A: ok=False;break
                s_=w[0]//A
                if (w[1]-s_*B)%Dd: ok=False;break
            if not ok: continue
            sq=[O.mul(p_,q_) for p_ in (b1,b2) for q_ in (b1,b2)]
            if ideal_eq(O,sq,nR):
                # invertible: b * conj(b) = c R0
                cb=[(v[0]+v[1]*t,-v[1]) for v in (b1,b2)]
                pr=[O.mul(p_,q_) for p_ in (b1,b2) for q_ in cb]
                if ideal_eq(O,pr,[(c,0),(0,c)]): return True
    return False

if __name__=='__main__':
    from fields import s2fields
    bad=0; tot=0; cnt=[0,0]
    for D,pre,per in s2fields(int(sys.argv[1])):
        f=field(D); u,k,tau=f['u'],f['k'],f['tau']
        for x1,x2,a in X1_iter(f):
            X=[[x1,a],[a,x2]]; X2=matmul(X,X)
            N1=[[(1 if i==j else 0)+tau*X[i][j]-k*X2[i][j] for j in range(2)] for i in range(2)]
            dN=N1[0][0]*N1[1][1]-N1[0][1]**2
            if isqrt(dN)**2!=dN: continue
            if a==0: continue
            ce=C_exists(X,N1); ic=ideal_crit(X,N1,u,k)
            tot+=1; cnt[ce]+=1
            if ce!=ic:
                bad+=1
                if bad<15: print('MISMATCH',D,u,k,X,ce,ic)
    print('total',tot,'Cexists',cnt,'mismatch',bad)
