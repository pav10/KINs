# Partial scan: fields with few square-free parts of indecomposable norms (=> possibly small kappa_sq),
# then exact kappa_sq (FieldData) and the exact decision S == kappa_sq (kappa_test) when kappa <= KMAX.
import sys, json, time
from math import isqrt
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src')); sys.path.insert(0, '.')
a, b, step, off, KMAX, out = (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                              int(sys.argv[5]), sys.argv[6])
N = b + 10
sq = list(range(N + 1))           # squarefree part table
for p in range(2, isqrt(N) + 1):
    pp = p * p
    for m in range(pp, N + 1, pp):
        while sq[m] % pp == 0: sq[m] //= pp
def sqf(D): return sq[D] == D
import os
PLIM = int(os.environ.get("PLIM", "8"))
def cfdata(D):
    if D % 4 == 1: P, Q = 1, 2
    else: P, Q = 0, 1
    r = isqrt(D)
    u0 = (P + r) // Q
    P = u0 * Q - P; Q = (D - P * P) // Q
    start = (P, Q); us = []
    while True:
        a_ = (P + r) // Q; us.append(a_)
        P = a_ * Q - P; Q = (D - P * P) // Q
        if (P, Q) == start: break
    return u0, us
def norm(D, x, y):   # element x + y*omega
    if D % 4 == 1: return x * x + x * y - ((D - 1) // 4) * y * y
    return x * x - D * y * y
def elem(D, p, q):   # convergent p/q of omega -> element p - q*omega' as x + y omega
    if D % 4 == 1: return (p - q, q)
    return (p, q)
def sqf_parts(D, limit):
    u0, us = cfdata(D); s = len(us)
    cf = [u0] + us * 4
    # convergents of omega: p_{-1}=1,q_{-1}=0 ; p_0=u0,q_0=1
    P = [1, u0]; Qn = [0, 1]
    for k in range(1, 2 * s + 3):
        P.append(cf[k] * P[-1] + P[-2]); Qn.append(cf[k] * Qn[-1] + Qn[-2])
    # index shift: list index i <-> k = i-1
    parts = set(); nedges = s // 2 if s % 2 == 0 else s
    k = -1; done = 0
    while done < nedges:
        i = k + 1
        x0, y0 = elem(D, P[i], Qn[i]); x1, y1 = elem(D, P[i + 1], Qn[i + 1])
        u = cf[k + 2]
        for t in range(u):
            n = norm(D, x0 + t * x1, y0 + t * y1)
            assert n > 0, (D, k, t, n)
            parts.add(sq[n])
            if len(parts) > limit: return s, None
        k += 2; done += 1
    return s, parts
if __name__ == '__main__':
    from complete import FieldData
    from kappa_test import kappa_test
    with open(out, 'w') as f:
        for D in range(a, b + 1):
            if D % step != off or not sqf(D): continue
            s, parts = sqf_parts(D, PLIM)
            if parts is None: continue
            fd = FieldData(D); k = len(fd.class_reps)
            rec = dict(D=D, s=s, nparts=len(parts), kappa=k)
            if 3 <= k <= KMAX:
                r = kappa_test(D, fd); rec.update(eq=r['eq'], reason=r['reason'])
            elif k <= 2: rec.update(eq=True, reason='kappa<=2')
            f.write(json.dumps(rec) + '\n'); f.flush()
