import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0, (_R + '/scripts/r18/ternary'))
sys.path.insert(0,(_R + '/src'))
from indec import cf_list
from math import gcd, isqrt
def sqfree(n):
    p = 2
    while p*p <= n:
        if n % (p*p) == 0: return False
        p += 1
    return True
out = []
if __name__ != "__main__": q_range = []
else: q_range = range(2, 40)
for q in q_range:
    for c in range(2, 400):
        num = c*c + c*q*q - 1
        if num % (2*q): continue
        a = num // (2*q); D = a*a + c
        if gcd(c, 2*a) != 1: continue
        cf, _, s = cf_list(D, 12)
        out.append((q, c, a, D, D % 4, s, cf[:s+1], sqfree(D)))
for o in out[:60]: print(o)
