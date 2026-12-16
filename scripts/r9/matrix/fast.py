"""Fast exact S(K,2) for s=1 fields via the Gram model:
S = max #classes of diag(X), X in Sym_j(Z), j<=4, I+eps X totally PSD of rank<=2.
j=4 <-> (A,B) quaternion pairs (unimodular);  j=3 <-> char poly (x^2-mx-1)(x-r), 0<=r<=m."""
import sys, json, time
from math import isqrt, gcd
from fractions import Fraction as F
from model import is_square, mul, alpha
from quat import reps3

def valid(m):
    sq = lambda n: all(n % (p*p) for p in range(2, isqrt(n)+1))
    if m % 2: return sq(m*m+4)
    n = m//2; return n % 2 == 1 and sq(n*n+1)

def class_ids(m):
    """class id of alpha_t = 1 + t eps, t = 0..m (exact square-class test)."""
    Dl = m*m+4
    reps, ids = [], []
    for t in range(m+1):
        a = alpha(2*t-m, m)
        for i, r in enumerate(reps):
            if is_square(*mul(a, r, Dl), Dl):
                ids.append(i); break
        else:
            reps.append(a); ids.append(len(reps)-1)
    return ids

def unimod_best(m, ids):
    g = 1 if m % 2 else 2
    D = m*m+4 if m % 2 else (m*m+4)//4
    best = (0, None)
    for d1 in range(1, isqrt(D)+1):
        if D % d1: continue
        RA = reps3(d1); RB = reps3(D//d1)
        seen = set()
        for A in RA:
            key = tuple(sorted(map(abs, A)))
            if key in seen: continue
            seen.add(key)
            for B in RB:
                if g == 1 and any((A[l]-B[l]) % 2 for l in range(3)): continue
                c = [g*A[l]*B[l] for l in range(3)]
                for sgn in (1, -1):
                    y = [sgn*v for v in (-(c[0]+c[1]+c[2]), -c[0]+c[1]+c[2], c[0]-c[1]+c[2], c[0]+c[1]-c[2])]
                    t = [(v+m)//2 for v in y]
                    n = len({ids[x] for x in t})
                    if n > best[0]: best = (n, dict(d1=d1, A=A, B=B, t=sorted(t)))
    return best

def triple_search(m, ids, need=3, allsol=False):
    """find t1<=t2<=t3 in [0,m] with >= need distinct classes and X_3 symmetric integral
    with diag t, char poly (x^2-mx-1)(x-r), 0<=r<=m."""
    maxR = 3*m*m+10
    two = {}
    for b in range(0, isqrt(maxR)+1):
        for c in range(0, isqrt(maxR-b*b)+1):
            two.setdefault(b*b+c*c, []).append((b, c))
    sols = []
    for t1 in range(0, m+1):
        for t2 in range(t1, m+1):
            for t3 in range(t2, m+1):
                if len({ids[t1], ids[t2], ids[t3]}) < need: continue
                r = t1+t2+t3-m
                if r < 0 or r > m: continue
                R = t1*t2+t1*t3+t2*t3 - m*r + 1
                if R < 0: continue
                found = None
                for a in range(-isqrt(R), isqrt(R)+1):
                    for (b0, c0) in two.get(R-a*a, ()):
                        for b in {b0, -b0}:
                            for c in {c0, -c0}:
                                if t1*t2*t3 + 2*a*b*c - t1*c*c - t2*b*b - t3*a*a == -r:
                                    found = (a, b, c); break
                            if found: break
                        if found: break
                    if found: break
                if found:
                    sols.append(dict(t=(t1, t2, t3), r=r, abc=found))
                    if not allsol: return sols
    return sols

if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for m in range(lo, hi+1):
        if not valid(m): continue
        t0 = time.time()
        ids = class_ids(m)
        kappa = len(set(ids))
        D = m*m+4 if m % 2 else (m*m+4)//4
        ub = unimod_best(m, ids)
        if ub[0] >= 3:
            S = ub[0]; tr = None
        else:
            tr = triple_search(m, ids)
            S = 3 if tr else (2 if kappa >= 2 else 1)
        print(json.dumps(dict(m=m, D=D, kappa=kappa, S=S, unimod=ub[0], uw=ub[1],
                              triple=tr[0] if tr else None, sec=round(time.time()-t0, 2))), flush=True)
