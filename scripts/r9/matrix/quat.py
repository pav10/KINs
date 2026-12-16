"""Quaternion parametrisation of unimodular s=1 lattices: Y = g L_A R_B."""
from math import isqrt
from itertools import permutations, product
from model import nclasses, class_partition

def qmul(p, q):
    a1,b1,c1,d1 = p; a2,b2,c2,d2 = q
    return (a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2,
            a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2)

def LR(A, B):
    """matrix of x -> A x B on basis 1,i,j,k (A,B pure, given as 3-vectors)."""
    a = (0,)+tuple(A); b = (0,)+tuple(B)
    E = [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]
    cols = [qmul(qmul(a, e), b) for e in E]
    return [[cols[j][i] for j in range(4)] for i in range(4)]

def reps3(N, primitive=True):
    out = []
    r = isqrt(N)
    for x in range(-r, r+1):
        for y in range(-r, r+1):
            z2 = N-x*x-y*y
            if z2 < 0: continue
            z = isqrt(z2)
            if z*z != z2: continue
            for zz in {z, -z}:
                v = (x, y, zz)
                from math import gcd
                if primitive and gcd(gcd(abs(x), abs(y)), abs(zz)) != 1: continue
                out.append(v)
    return out

def unimod_AB(m):
    """diag multisets of all unimodular Y via (A,B); also returns witnesses."""
    Dl = m*m+4
    g = 1 if m % 2 else 2
    D = Dl if m % 2 else Dl//4
    res = {}
    for d1 in range(1, D+1):
        if D % d1: continue
        RA = reps3(d1); RB = reps3(D//d1)
        # up to symmetry fix A up to signed perms: canonical A with sorted abs
        seenA = set()
        for A in RA:
            key = tuple(sorted(map(abs, A)))
            if key in seenA: continue
            seenA.add(key)
            for B in RB:
                if g == 1 and any((A[l]-B[l]) % 2 for l in range(3)): continue
                c = [g*A[l]*B[l] for l in range(3)]
                y = (-(c[0]+c[1]+c[2]), -c[0]+c[1]+c[2], c[0]-c[1]+c[2], c[0]+c[1]-c[2])
                t = tuple(sorted(y))
                if t not in res: res[t] = (d1, A, B)
    return res

if __name__ == "__main__":
    import sys
    from model import unimodular_diags
    for m in map(int, sys.argv[1:]):
        R = unimod_AB(m)
        S1 = set(R) | {tuple(sorted(-x for x in t)) for t in R}
        S2 = unimodular_diags(m)
        print(m, len(S1), len(S2), S1 == S2)
