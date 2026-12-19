import sys, json, time
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src')); sys.path.insert(0, '.')
from complete import FieldData
from kappa_test import kappa_test
from stats import sqf
c, nmax, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]   # D = n^2 - c
with open(out, 'w') as f:
    for n in range(2, nmax + 1):
        D = n * n - c
        if D < 2 or not sqf(D): continue
        fd = FieldData(D); k = len(fd.class_reps)
        rec = dict(n=n, D=D, kappa=k)
        if k <= 12:
            r = kappa_test(D, fd); rec.update(s=r['s'], eq=r['eq'], reason=r['reason'])
        f.write(json.dumps(rec) + '\n'); f.flush()
