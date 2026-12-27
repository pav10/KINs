"""field + run data from D using repo code (read-only): returns al, mu of the first run edge, eps, frame Gram."""
from tern import *
from edgemodel import field
from flist import cf_period
from runs import runs
from rqf import fundamental_unit
def run_edge(D):
    cf = cf_period(D); s = len(cf); r, aa, bb, st = runs(cf); fld = field(D)
    e = fld['edges'][st]
    return dict(cf=cf, s=s, r=r, a=aa, b=bb, st=st, al=e['al'], mu=e['mu'], fld=fld)
def frameG(D, al, mu, a, i, m):
    q = lambda k: QF(D, k, 0)
    assert m * m == 1 + i * (a - i)
    return [[al + q(i) * mu, q(m) * mu], [q(m) * mu, al + q(a - i) * mu]]
