import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Probe (question 1): unimodular ternary trace-form lattices M_w = (O_K[g], Tr_{F/K}(w x y / f'(g))),
F = K(g), g a root of the cubic f with Z[g] maximal, gcd(disc f, disc K) = 1, w a unit of F with
w/f'(g) totally positive.  These are Z[g]-stable unimodular lattices whose frames may lie in the
Q-structures u*Q(g), u in O_F^x (irrational C).  Prints s_sq and per-edge counts (tern.classes, exact).
usage: python3 cubtr.py D [f]   (f as PARI polynomial in x, default x^3-x^2-2*x+1)"""
import sys, itertools
sys.path.insert(0, _R+"/scripts/r15/rank")
import tern
from tern import QF, F
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
D = int(sys.argv[1]); fpol = sys.argv[2] if len(sys.argv) > 2 else "x^3-x^2-2*x+1"
pari(f"K=nfinit(y^2-{D}); f={fpol}; rnf=rnfinit(K,f); bnf=bnfinit(rnf.polabs,1)")
nu = int(pari("#bnf.fu"))
units = ["-1"] + [f"rnfeltabstorel(rnf,bnf.fu[{i+1}])" for i in range(nu)]
pari("U=[" + ",".join(units) + "]")
pari("fp=Mod(deriv(f),f)")
def toQF(e):   # e: pari polmod/scalar in y
    a = pari(f"lift(liftall({e}))") if False else None
    pol = pari(f"lift(Mod(liftall({e}),y^2-{D}))")
    a0 = pari(f"polcoef({pol},0,y)"); a1 = pari(f"polcoef({pol},1,y)")
    return QF(D, F(str(a0)), F(str(a1)))
from fractions import Fraction
seen = []
res = []
for ex in itertools.product((0, 1), repeat=nu + 1):
    pari("w=Mod(1,f)")
    for i, e in enumerate(ex):
        if e: pari(f"w=w*U[{i+1}]")
    try:
        G = [[toQF(f"rnfelttrace(rnf, lift(w*Mod(x,f)^({a}+{b})/fp))") for b in range(3)] for a in range(3)]
    except Exception as er:
        print("err", er); continue
    try:
        det = tern.check_classical_tp(G)
    except AssertionError:
        continue
    cls, per = tern.classes(D, G)
    k = [len(p) for p in per]
    res.append((len(cls), k, ex))
    print(ex, "s_sq =", len(cls), "per-edge", k, "det", det, flush=True)
s = len(tern.edge_deltas(D))
print("D", D, "s", s, "max", max(r[0] for r in res) if res else None, "#lattices", len(res))
