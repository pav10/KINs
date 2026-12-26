"""Blocks (u_1,b_1),...,(u_l,b_l), l = 1..3, entries <= B: is the transfer C = prod C(u_i,b_i) of the form
[[c11,c12],[nu c12, c11 + tau c12]] with nu, tau integers (necessary for propagation W = p + qX, W symmetric)?
and is c11 + c12 rho a square in Z[rho]?  Report non-constant blocks (not all (u_i,b_i) equal)."""
import itertools
def C(u,b): return [[1,b],[u,1+u*b]]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
from math import isqrt
def square_root(c11,c12,tau,nu):
    for q in range(1,isqrt(abs(c12))+3):
        # 2pq + tau q^2 = c12 -> p = (c12 - tau q^2)/(2q)
        for qq in (q,-q):
            num=c12-tau*qq*qq
            if num%(2*qq)==0:
                p=num//(2*qq)
                if p*p+nu*qq*qq==c11: return (p,qq)
    return None
out=[]
for l,B in ((1,30),(2,9),(3,5)):
    for blk in itertools.product(range(1,B+1),repeat=2*l):
        pairs=[(blk[2*i],blk[2*i+1]) for i in range(l)]
        M=[[1,0],[0,1]]
        for u,b in pairs: M=mm(M,C(u,b))
        c11,c12,c21,c22=M[0][0],M[0][1],M[1][0],M[1][1]
        if c21%c12 or (c22-c11)%c12: continue
        nu=c21//c12; tau=(c22-c11)//c12
        w=square_root(c11,c12,tau,nu)
        if w is None: continue
        if len(set(pairs))>1 or l==1: out.append((l,pairs,tau,nu,w))
import collections
print(collections.Counter(o[0] for o in out))
[print(o) for o in out if o[0]>1]
