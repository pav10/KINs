import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, os
KINS=_R
for p in ("scripts/r15/rank","scripts/r15/limsup","scripts/r14/frames","src","scripts/r11/edges","scripts/r13/runs"):
    sys.path.insert(0, os.path.join(KINS,p))
from tern import *            # classes, bform, free_basis, check_classical_tp, diag_sum, omega
import ov
from lib import run_data, sqfree
from fractions import Fraction as F
from rqf import QF, same_square_class
def setup(U,a,r,t,m):
    P=ov.runP(U,a,r); d=run_data(P,t); D=d['D']
    al,mu=d['al'],d['mu']
    def G(i):
        mX=ov.isqrt(1+i*(a-i)); assert mX*mX==1+i*(a-i)
        return [[al(1)+mu(1)*i, mu(1)*mX],[mu(1)*mX, al(1)+mu(1)*(a-i)]]
    return D,d,G
