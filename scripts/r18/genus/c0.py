import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
# Lemma Y0: square classes (mod K^x2) of indecomposables with N(gamma) in a0*Q^2 number <= 2^{omega(a0)} * |Cl(K)[2]| * 2.
# Tested with the bound |Cl(K)[2]| <= 2^{omega(Delta)-1} (genus theory) -- i.e. we test the weaker  2^{omega(a0)+omega(4D)}.
import sys
sys.path.insert(0, (_R + '/scripts'))
from r3_tools import field, Sieve, has_H, cf_sqrt, sqfree
hi = int(sys.argv[1]); sv = Sieve(4*hi)
def sqf_ok(D):
    return all(e == 1 for e in sv.factor(D).values())
worst = 0; tested = 0; viol = 0
for D in range(7, hi, 4):
    if not sqf_ok(D) or not has_H(D): continue
    rec = field(D, sv, need_reps=True); tested += 1
    cnt = {}
    for mem in rec['members']:
        a0 = sqfree(sv.factor(mem[0][3]))
        cnt[a0] = cnt.get(a0, 0) + 1
    wD = len(sv.factor(4*D))
    for a0, c in cnt.items():
        b = 2 ** (len(sv.factor(a0)) + wD)
        if c > b: viol += 1; print('VIOL', D, a0, c, b)
        worst = max(worst, c / b)
print('fields', tested, 'violations', viol, 'max ratio', worst)
