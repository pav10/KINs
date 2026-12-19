import sys, json, time
sys.path.insert(0,'.')
from kappa_test import kappa_test
from stats import sqf
a, b, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
off = int(sys.argv[5]) if len(sys.argv) > 5 else 0
with open(out, 'w') as f:
    for D in range(a, b+1):
        if not sqf(D) or (D % step) != off: continue
        t = time.time()
        r = kappa_test(D); r['tsec'] = round(time.time()-t, 2)
        f.write(json.dumps(r)+'\n'); f.flush()
