import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
exec(open('g2check.py').read().split('worst = 0')[0])
lo, hi = 9, 0; plo = phi = None
for line in gzip.open(_R+'/data/r3_scan_1e6.jsonl.gz', 'rt'):
    r = json.loads(line); p = r['D']
    if p < 1000: continue
    s = math.isqrt(p); u = np.arange(-s, s+1); x = int(d3[p-u*u].sum())/(p**.5*math.log(p)**2)
    if x < lo: lo, plo = x, p
    if x > hi: hi, phi = x, p
print('p>=1000: min', lo, plo, 'max', hi, phi)
