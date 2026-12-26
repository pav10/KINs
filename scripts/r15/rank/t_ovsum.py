import os as _os
"""Addendum: orthogonal sum of TQ unimodular overlattices M ⊃ M_{X_k} (J = m^2) for several interior X_k
of the same a.  Reads TQ/ov.py read-only.  Usage: t_ovsum.py U a r nfields [addone]"""
import sys, json, time
sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../limsup"))
from tern import *
import ov
from lib import run_data, yfield, sqfree
from flist import cf_period
from math import gcd
U, a, r, nf = map(int, sys.argv[1:5]); addone = len(sys.argv) > 5
XS = ov.Xs(a); XS = [(i, m) for (i, m) in XS if i < a - i]
cnt = 0
for P, t, J, m in ov.members(U, a, r, kmax=400000):
    # (H') : no prime of m divides gcd(a-2i, m_X)
    if any(gcd(gcd(a - 2 * i, mX), m) > 1 for i, mX in XS): continue
    d = run_data(P, t); D = d['D']
    if not sqfree(D) or cf_period(D)[:-1] != P: continue
    al, mu = d['al'], d['mu']
    blocks = []
    for (i, mX) in XS:
        G = [[al(1) + mu(1) * i, mu(1) * mX], [mu(1) * mX, al(1) + mu(1) * (a - i)]]
        assert G[0][0] * G[1][1] - G[0][1] * G[0][1] == d['eps'] * J
        basis, w = ov.overlattice(G, m, D)
        assert all(ov.Bform(G, u, v).is_integral() for u in basis for v in basis)
        blocks.append((G, basis))
    if addone: blocks.append(([[QF(D, 1, 0)]], [(QF(D, 1, 0),), (omega(D),)]))
    R = sum(len(g) for g, _ in blocks); z = QF(D, 0, 0)
    Gs = diag_sum(*[g for g, _ in blocks]); bas = []; off = 0
    for g, b in blocks:
        k = len(g)
        for v in b: bas.append(tuple([z] * off + list(v) + [z] * (R - off - k)))
        off += k
    t1 = time.time(); cl, per = classes(D, Gs, bas)
    print(json.dumps(dict(U=U, a=a, r=r, s=2 * r + 4, t=t, m=m, D=D, X=XS, rank=R, classes=len(cl),
                          per=[len(v) for v in per], sec=round(time.time() - t1, 1))), flush=True)
    cnt += 1
    if cnt >= nf: break
