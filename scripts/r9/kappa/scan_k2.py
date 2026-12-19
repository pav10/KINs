# kappa_sq <= 2 classification scan (s even part): necessary prefilter
#   u_odd = 1 (per-edge lemma on <1,eta>) and every vertex norm a perfect square,
# then exact kappa_sq via FieldData on the survivors with s >= 4.
import sys, json
from math import isqrt
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from scan_sq import cf, sqf
a, b, step, off, out = map(int, sys.argv[1:5]) + [None] if False else (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
res = []
with open(out, 'w') as f:
    for D in range(a, b+1):
        if D % step != off or isqrt(D)**2 == D: continue
        us, Qs, Q0 = cf(D)
        s = len(us)
        if s % 2 or s == 2: continue
        if any(us[i] != 1 for i in range(0, s, 2)): continue
        vn = [Qs[k]//Q0 for k in range(1, s-1, 2)]
        if not all(isqrt(v)**2 == v for v in vn): continue
        if not sqf(D): continue
        from complete import FieldData
        fd = FieldData(D)
        f.write(json.dumps(dict(D=D, s=s, us=us, vn=vn, kappa=len(fd.class_reps)))+'\n'); f.flush()
