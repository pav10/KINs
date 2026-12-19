import sys, json
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src')); sys.path.insert(0, '.')
from kappa_test import kappa_test
inp, out = sys.argv[1], sys.argv[2]
done = set()
try:
    done = {json.loads(l)['D'] for l in open(out)}
except FileNotFoundError: pass
with open(out, 'a') as f:
    for l in open(inp):
        r = json.loads(l)
        if r['D'] in done: continue
        t = kappa_test(r['D'])
        t['us'] = r['us']; t['vn'] = r['vn']
        f.write(json.dumps(t) + '\n'); f.flush()
