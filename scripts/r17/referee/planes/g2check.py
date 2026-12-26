import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# Prop G2 check: Sum_G s_sq = Sum_c n(c) = nu_sum (Thm 13.3 / 11.3, p prime) <= 2 Sum_{|u|<sqrt p} d3(p-u^2)
import gzip, json, numpy as np, math
N = 10**6 + 1
spf = np.zeros(N, dtype=np.int64)
for i in range(2, N):
    if spf[i] == 0:
        spf[i::i][spf[i::i] == 0] = i
d3 = np.ones(N, dtype=np.int64); d3[0] = 0
for n in range(2, N):
    p = spf[n]; m = n; e = 0
    while m % p == 0: m //= p; e += 1
    d3[n] = d3[m]*(e+1)*(e+2)//2
worst = 0; cnt = 0; viol = 0; tight = []
for line in gzip.open(_R+'/data/r3_scan_1e6.jsonl.gz', 'rt'):
    r = json.loads(line); p = r['D']; s = math.isqrt(p)
    u = np.arange(-s, s+1); S3 = int(d3[p - u*u].sum())
    cnt += 1; rat = r['nu_sum']/(2*S3); worst = max(worst, rat)
    if rat > 1: viol += 1; print('VIOL', p, r['nu_sum'], S3)
    # avg bound with 4/h vs 8/h
    if p in (43, 691, 5419, 12511, 98179, 999959) or (cnt % 20000 == 0):
        print(p, 'nu_sum', r['nu_sum'], '2*S3', 2*S3, 'avg', r['nu_sum']/(r['h8']//2), 'bound4/h', 4*S3/r['h8'], 'S3/(sqrt p ln^2p)', round(S3/(p**.5*math.log(p)**2),3))
print('primes', cnt, 'violations', viol, 'max nu_sum/(2 S3)', worst)
