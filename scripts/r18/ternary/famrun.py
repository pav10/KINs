import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys
sys.path.insert(0, (_R + '/scripts/r18/ternary')); sys.path.insert(0, (_R + '/src'))
from indec import cf_list
from math import gcd
from fam import sqfree
from evalv import evalY
q = int(sys.argv[1]); v = eval(sys.argv[2]); cmax = int(sys.argv[3])
Y = [[v[i]*v[j] for j in range(3)] for i in range(3)]
for c in range(2, cmax):
    num = c*c + c*q*q - 1
    if num % (2*q): continue
    a = num // (2*q); D = a*a + c
    if D % 4 in (0, 1) or not sqfree(D) or gcd(c, 2*a) != 1: continue
    cf, _, s = cf_list(D, 12)
    r = evalY(D, 0, Y, verbose=False)
    print(q, c, a, D, s, cf[:s+1], r[0] if r else None, r[1][:2] if r else None, flush=True)
