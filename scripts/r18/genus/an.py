import json, sys
from math import log, sqrt
rows = [json.loads(l) for f in sys.argv[1:] for l in open(f)]
rows = [r for r in rows if r['p'] > 1000]
def bins(key):
    out = {}
    for r in rows:
        b = int(log(r['p'])*2)/2
        out.setdefault(b, []).append(key(r))
    for b in sorted(out):
        v = out[b]; v.sort()
        print(f"  ln p {b:5.1f} n={len(v):4d} mean={sum(v)/len(v):8.3f} med={v[len(v)//2]:8.3f} max={v[-1]:8.3f}")
print("PP*/sqrt p");     bins(lambda r: r['PPstar']/sqrt(r['p']))
print("PP*/(sqrt p log^2 p)"); bins(lambda r: r['PPstar']/(sqrt(r['p'])*log(r['p'])**2))
print("PP*/(2iota)^2");  bins(lambda r: r['PPstar']/(2*r['iota'])**2)
print("PP*/((2iota)^2/(h/2))");  bins(lambda r: r['PPstar']/((2*r['iota'])**2/(r['h']/2)))
print("M2/(Fsum^2/(h/2))  [second moment / first-moment^2 per class]");  bins(lambda r: r['M2']/((r['Fsum'])**2/(r['h']/2)))
print("mmax^2/PP*"); bins(lambda r: r['mmax']**2/r['PPstar'])
print("mmax / s"); bins(lambda r: r['mmax']/r['s'])
print("sqrt(W2)/ s"); bins(lambda r: sqrt(r['W2'])/r['s'])
# regression of log PP* on log p, restricted to h(K)-irrelevant
import statistics
xs=[log(r['p']) for r in rows]; ys=[log(r['PPstar']) for r in rows]
mx,my=statistics.mean(xs),statistics.mean(ys)
b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs)
print("slope log PP* vs log p:", round(b,3))
ys=[log(r['PPstar']/(2*r['iota'])**2*r['h']) for r in rows]
