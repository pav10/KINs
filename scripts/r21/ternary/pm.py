"""Pure pencil model (superset): forms on Z^3, P0+P2 = w P1, all integral pos. def.
Case B: P1 = I, P0 = M, P2 = wI - M.   Case A: P0 = I, P1 = X, P2 = wX - I (X <= c I).
Points = norm-1 vectors (mod +-) of P0, P1, P2 (union).  Report configurations with >= 7 points and whether
they are orthogonally split: U = Zx (+) U' with x orthogonal to U' for all P_k and U' a chain (all P_k|U' det 1)."""
import itertools, math, sys
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def posdef(M):
    return M[0][0]>0 and M[0][0]*M[1][1]-M[0][1]**2>0 and det3(M)>0
def qf(M,v): return sum(v[i]*M[i][j]*v[j] for i in range(3) for j in range(3))
def bf(M,u,v): return sum(u[i]*M[i][j]*v[j] for i in range(3) for j in range(3))
def adj(M):
    return [[(M[(j+1)%3][(i+1)%3]*M[(j+2)%3][(i+2)%3]-M[(j+1)%3][(i+2)%3]*M[(j+2)%3][(i+1)%3]) for j in range(3)] for i in range(3)]
def n1(M):
    """all v (mod sign) with M(v)=1, exact; M integral pos def. Fincke-Pohst via exact LDL (Fractions)."""
    from fractions import Fraction as F
    d=det3(M); a=adj(M)
    # v3 bound: v3^2 <= a33/d
    out=[]
    b3=int(math.isqrt(a[2][2]//d))+1
    m11,m12,m22=M[0][0],M[0][1],M[1][1]; d2=m11*m22-m12*m12
    for v3 in range(0,b3+1):
        if v3*v3*d>a[2][2]: break
        # minimise over v1,v2: residual = M33 v3^2 - ... ; solve 2x2: q(v1,v2) + 2 v3 (m13 v1 + m23 v2) + m33 v3^2 = 1
        # v2 bound from completing: for fixed v3,v2: quadratic in v1
        # v2 range: brute via Schur: min over v1 real.
        c1=M[0][2]*v3; c2=M[1][2]*v3; c0=M[2][2]*v3*v3
        # q2(v2) = min_v1 ... = (d2 v2^2 + 2 v2 (m11 c2 - m12 c1) + m11 c0 - c1^2)/m11 <= 1
        A=d2; B=m11*c2-m12*c1; C=m11*c0-c1*c1-m11
        disc=B*B-A*C
        if disc<0: continue
        s=math.isqrt(disc)
        lo=(-B-s-1)//A-1; hi=(-B+s+1)//A+1
        for v2 in range(lo,hi+1):
            # m11 v1^2 + 2 v1 (m12 v2 + c1) + (m22 v2^2 + 2 c2 v2 + c0 - 1) = 0
            bb=m12*v2+c1; cc=m22*v2*v2+2*c2*v2+c0-1
            dd=bb*bb-m11*cc
            if dd<0: continue
            r=math.isqrt(dd)
            if r*r!=dd: continue
            for num in (-bb+r,-bb-r):
                if num%m11==0:
                    v=(num//m11,v2,v3)
                    if qf(M,v)==1:
                        if v3==0 and (v2<0 or (v2==0 and v[0]<0)): continue
                        if v not in out: out.append(v)
    return out
def split(P,Q):
    """exists primitive x and binary U' with Z^3 = Zx (+) U', x P- and Q-orthogonal to U', P|U',Q|U' and (third) det 1?
    Equivalent: exists x with x^{perp P} = x^{perp Q} =: U' (as lattices), Zx+U' = Z^3, and dets of P|U', Q|U' = 1.
    Test: candidate x among small vectors; U' = ker of row xP (must equal ker of xQ, i.e. xP parallel xQ)."""
    return None
