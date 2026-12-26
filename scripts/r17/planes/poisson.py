import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# HEURISTIC test: is nu*(p) = max_c n(c) consistent with the maximum of |A|/2 independent 2*Poisson(avg/2) variables?
# (n(c) = n(c^-1), n(c) even).  Prediction: median of that maximum.  Report mean actual/predicted per decade.
import gzip, json, math
def pois_tail(lam, k):  # P(X >= k)
    if k <= 0: return 1.0
    s = 0.0; t = math.exp(-lam)
    for i in range(k): s += t; t *= lam/(i+1)
    return max(0.0, 1 - s)
def pred(avg, A):
    n = max(1, A//2); lam = avg/2
    k = 0
    while True:
        # P(max < 2k+2) = (1 - tail(k+1))^n ; median: first k with that >= 1/2
        if (1 - pois_tail(lam, k+1))**n >= 0.5: return 2*k
        k += 1
bins = {}
for line in gzip.open(_R+'/data/r3_scan_1e6.jsonl.gz', 'rt'):
    r = json.loads(line); p = r['D']
    if p < 1000: continue
    A = r['h8']//2; avg = r['nu_sum']/A
    pr = pred(avg, A); b = int(math.log10(p))
    st = bins.setdefault(b, [0, 0.0, 0.0, 0.0, 0])
    st[0] += 1; st[1] += r['nu_max']/max(pr, 1); st[2] += r['nu_max']; st[3] += pr; st[4] += (r['nu_max'] > pr + 4)
for b, st in sorted(bins.items()):
    print('decade 10^%d: n=%d  mean actual=%.1f  mean Poisson-pred=%.1f  mean ratio=%.2f  frac(actual > pred+4)=%.3f' % (b, st[0], st[2]/st[0], st[3]/st[0], st[1]/st[0], st[4]/st[0]))
