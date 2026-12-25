"""Re-certify J = 1 frame lattices: S(K,2) >= s_sq(M_X) = 2s (upper bound 2s from Cor 16.2)."""
import sys, json, time
from math import isqrt
from sympy import factorint
from qa import *
from senum import *

def cf_omega(d):
    """period of CF of omega_K for squarefree d (own algorithm)"""
    if d % 4 == 1: P0, Q0, DD = 1, 2, d
    else: P0, Q0, DD = 0, 1, d
    r = isqrt(DD)
    P, Q = P0, Q0
    seq = []; seen = {}
    while True:
        a = (P + r)//Q if Q > 0 else -((-(P + r))//(-Q))
        # floor((P+sqrt(DD))/Q) exactly
        a = (P + r)//Q
        while (a+1)*Q <= P + r: a += 1
        st = (P, Q)
        if st in seen:
            k = seen[st]; return seq[k:]
        seen[st] = len(seq); seq.append(a)
        P = a*Q - P; Q = (DD - P*P)//Q

def run(a, i, m, U, r, t, X=None):
    P = [U] + [a]*(2*r+1) + [U]
    K, (h, g, _, h2) = field_of(P, t)
    Dy = K.Dy
    d = Dy if t % 2 else Dy//4
    if t % 2 == 0: assert Dy % 4 == 0
    f = factorint(d)
    sqf = all(e == 1 for e in f.values())
    ok_mod = (d % 4 == 1) if t % 2 else (d % 4 in (2, 3))
    per = cf_omega(d)
    X = X or [[i, m], [m, a-i]]
    assert X[0][0] + X[1][1] == a and X[0][0]*X[1][1] - X[0][1]**2 == -1
    B = betas(K, P, len(P)+3)
    G = [[K.add(B[1], K.sc(X[0][0], B[2])), K.sc(X[0][1], B[2])],
         [K.sc(X[0][1], B[2]), K.add(B[1], K.sc(X[1][1], B[2]))]]
    det = K.add(K.mul(G[0][0], G[1][1]), K.sc(-1, K.mul(G[0][1], G[0][1])))
    eps = B[len(P)]
    t1 = time.time()
    ncl, pe, vals = s_sq(K, P, G, d)
    return dict(r=r, s=2*r+4, a=a, U=U, t=t, d=d, sqfree=sqf, mod4ok=ok_mod,
                period=per, period_ok=(per == P + [t] or per == [t] + P or len(per) == len(P)+1),
                h=h, det_is_eps=(det == eps), tp=(K.tp(G[0][0]) and K.tp(det)),
                classes=ncl, per_edge=pe, nvals=len(vals), sec=round(time.time()-t1, 1))

if __name__ == "__main__":
    cases = [(9, 1, 3, 13, 1, 2517), (12, 5, 6, 17, 2, 888594)]
    for c in cases:
        res = run(*c)
        res['period'] = str(res['period'])
        print(json.dumps(res))
