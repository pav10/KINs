# s even, all odd-index partial quotients 1, all vertex norms perfect squares (necessary for kappa<=2)
import sys
from math import isqrt
def cf(D):
    # CF of omega; returns partial quotients of period and Q's (normalised by Q0)
    if D % 4 == 1: P, Q = 1, 2
    else: P, Q = 0, 1
    Q0 = Q
    r = isqrt(D)
    seen = {}
    us, Qs = [], []
    # first make reduced: omega itself; skip preperiod: omega has preperiod length 1
    a = (P + r) // Q
    P = a*Q - P; Q = (D - P*P)//Q
    Qs.append(Q); start=(P,Q)
    while True:
        a = (P + r)//Q; us.append(a)
        P = a*Q - P; Q = (D - P*P)//Q
        if (P,Q) == start: break
        Qs.append(Q)
    return us, Qs, Q0
def sqf(D):
    r = isqrt(D)
    if r*r == D: return False
    p = 2
    while p*p <= D:
        if D % (p*p) == 0: return False
        p += 1
    return True
N = int(sys.argv[1]) if __name__ == "__main__" else 0
hits = []
for D in range(2, N+1 if __name__ == "__main__" else 0):
    if isqrt(D)**2 == D: continue
    us, Qs, Q0 = cf(D)
    s = len(us)
    if s % 2: continue
    if any(us[i] != 1 for i in range(0, s, 2)): continue   # us[0] = u1, us[2]=u3 ...
    # vertex norms: Q_{2j} / Q0 for j=1..s/2-1 ; Qs[0]=Q1, Qs[1]=Q2,...
    vn = [Qs[k]//Q0 for k in range(1, s-1, 2)]
    if all(isqrt(v)**2 == v for v in vn):
        if sqf(D): hits.append((D, s, us, vn))
for h in hits: print(h)
print(len(hits))
