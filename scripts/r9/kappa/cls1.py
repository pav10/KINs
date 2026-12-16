# For every maximal lattice (complete R1 enumeration): does it represent the class of 1 (resp. eta)?
# Record max s_sq among lattices representing [1], and among those representing [1] and [eta].
import sys, json
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from complete import complete_S, FieldData
from rqf import same_square_class, QF
D = int(sys.argv[1])
r = complete_S(D, free_too=False, record_all=True)
fd = FieldData(D)
one = QF(D, 1, 0)
eta = fd.eps if fd.Neps > 0 else fd.eps * fd.eps
def has(cl, x): return any(same_square_class(QF(D, *parse(c)), x) for c in cl)
from fractions import Fraction as F
def parse(c):
    c = c.strip('()'); a, b = c.split('*sqrt')[0].rsplit('+', 1)
    return F(a), F(b)
m1 = m1e = 0; n1 = 0
for rec in r['all']:
    cl = rec['classes']
    if has(cl, one):
        n1 += 1; m1 = max(m1, rec['s_sq'])
        if fd.Neps < 0 or has(cl, eta): m1e = max(m1e, rec['s_sq'])
print(json.dumps(dict(D=D, S=r['S'], kappa=r['kappa'], lat=len(r['all']), n_rep1=n1, max_s_with1=m1, max_s_with1eta=m1e)), flush=True)
