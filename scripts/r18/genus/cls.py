import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json
sys.path.insert(0, (_R + '/scripts')); sys.path.insert(0, '.')
from r3_tools import cf_sqrt, indec_data, Sieve, _is_prime
from pp import ideal_counts
from math import log
lo, hi, step = map(int, sys.argv[1:4])
sv = Sieve(4*hi); k = 0
for p in range(lo + (3-lo)%4, hi+1, 4):
    if not _is_prime(p): continue
    k += 1
    if k % step: continue
    cf = cf_sqrt(p); ind = indec_data(p, cf); disc = -8*p; cache = {}
    m = {}
    for (j,t,N) in ind:
        for f in ideal_counts(N, sv.factor(N), disc, cache): m[f] = m.get(f,0) + 2
    q = p ** 0.25
    big = max([v for f,v in m.items() if f[0] >= q] or [0])
    small = max([v for f,v in m.items() if f[0] < q] or [0])
    prin = m.get((1,0,2*p), 0)
    print(json.dumps(dict(p=p, s=len(cf[0])-1, mbig=big, msmall=small, mprin=prin, q=round(q,1))))
