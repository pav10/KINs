"""Records of the twisted cubic run lattice (a = t = 1, c1 = 1, c0 = 0): F = n(x^2-x-1)(x-1) + x y^2,
n = F_m F_{m-2} (u = F_{m-1}, v = F_m).  Usage: python3 records.py m1 m2 ...  (CERTIFIED via cert.certify)."""
import sys, time; sys.path.insert(0, '.')
from cert import certify, lucas
F = lucas(70)
for m in [int(s) for s in sys.argv[1:]]:
    v, u = F[m], F[m-1]; c1 = 1; n = v*(c1*v - u); t = time.time()
    o = certify(n, c1, u, v, K=70, verbose=False)
    r = o['run']
    print(f"m={m} n={n} (M)={o['M']} d_K={o['dK']} run=[{r[0]},{r[-1]}] len={len(r)} classes={o['classes']} "
          f"sqnormpairs={len(o['sqpairs'])} t={time.time()-t:.1f}s", flush=True)
    print(f"   field: n x^3 - 2n x^2 + x + n, i.e. {n}*x^3 - {2*n}*x^2 + x + {n}", flush=True)
