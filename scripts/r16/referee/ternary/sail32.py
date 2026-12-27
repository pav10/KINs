import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# Independent check of L3.2: (a) u_E < sqrt(Delta)/Q_E < u_E+2 ; (b) c_E(far vertex of E_m) = K(v0,u1,...,u_m)
# Sail built directly: alpha_i = p_i + q_i*omega' style via convergents of omega; verify total positivity explicitly.
import sys; sys.path.insert(0, _R+"/src")
from fractions import Fraction as F
from math import isqrt, sqrt
from indec import cf_list, convergents
from rqf import QF
def K(seq):
    a, b = 1, 0
    for x in seq: a, b = x*a + b, a
    return a
bad = 0; tested = 0
for D in [d for d in range(2, 3000) if all(d % (p*p) for p in range(2, isqrt(d)+1))]:
    cf, dl, s = cf_list(D, 60)
    if len(cf) < 40: continue
    w = QF(D, F(1,2), F(1,2)) if D % 4 == 1 else QF(D, 0, 1)
    cv = convergents(cf, 40)
    # alpha_i = p_i - q_i * omega' ; take conjugate sign so that the odd/even ones are tot.pos.
    wc = QF(D, F(-1,2), F(-1,2)) if D % 4 == 1 else QF(D, 0, -1)
    al = [QF(D, p, 0) - QF(D, q, 0) * wc for p, q in cv]
    al = [QF(D,1,0)] + al  # alpha_{-1}=1 shifted index: al[k] = alpha_{k-1}
    tp = [x.is_tot_pos() for x in al]
    Delta = D if D % 4 == 1 else 4*D
    # vertices = tot.pos. alphas with every other index; edge from vertex al[k] direction al[k+1], length cf[k+1]
    for k in range(0, 24):
        if not tp[k] or tp[k+1]: continue
        aE, mE, uE = al[k], al[k+1], cf[k+1]
        assert al[k+2] == aE + QF(D, uE, 0)*mE and al[k+2].is_tot_pos()
        Q = abs(mE.norm()); tested += 1
        if not (uE < sqrt(Delta)/Q < uE + 2): bad += 1; print("a fails", D, k)
        # delta: Tr(d aE)=1, Tr(d mE)=0  -> c_E(x) = alpha-coordinate
        def c(x):
            # solve x = c1 aE + c2 mE
            det = aE.a*mE.b - aE.b*mE.a
            return (x.a*mE.b - x.b*mE.a)/det
        for m in range(1, 6):
            far = al[k+2+2*m]
            seq = cf[k+2:k+2+2*m]   # v0,u1,...,v_{m-1},u_m
            if c(far) != K(seq): bad += 1; print("b fails", D, k, m, c(far), K(seq))
print("tested edges", tested, "failures", bad)
