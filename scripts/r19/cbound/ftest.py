import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""Test Lemma F (proofs.txt): every facet functional delta (Tr(delta x) = 1 on F) has N(delta)*d >= 1/gamma_3^3 = 1/2.
sails record: facet k = disc*N(gamma_F), d = integer distance r_F, delta = gamma_F/r_F, so N(delta)*d = k/r_F^3.
Prints min over facets of k/r_F^3 per field.  usage: ftest.py fields.jsonl start count"""
import sys, json, os
from fractions import Fraction
sys.path.insert(0, os.environ.get('SAILS_PATH', _os.environ.get('SAILS_PATH', _os.path.join(_R, '..', 'sails'))))
from sails.compute import compute_field
rows = [json.loads(l) for l in open(sys.argv[1])][int(sys.argv[2]):int(sys.argv[2])+int(sys.argv[3])]
for r in rows:
    rec = compute_field(r['coeffs'], tp_only=True).record()
    fs = rec['orthants'][0]['facets']
    vals = [Fraction(F['k']) / F['d']**3 for F in fs]
    print(json.dumps(dict(disc=rec['disc'], minNdelta_d=float(min(vals)), maxr=max(F['d'] for F in fs),
                          mink=min(F['k'] for F in fs))), flush=True)
