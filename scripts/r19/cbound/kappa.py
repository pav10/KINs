import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
"""kappa_sq(K): exact number of square classes mod K^{x2} of the indecomposables of K (sails list mod U+,
times representatives {1,u1,u2,u1u2} of U+/U+^2).  Distinct quadratic-character signatures at degree-1
primes => distinct classes (rigorous: if a*b = g^2 and p is prime to a, b, then chi_p(a) = chi_p(b));
equal signatures => exact square test of a*b (nfroots).  usage: kappa.py fields.jsonl start count"""
import sys, json, os
from fractions import Fraction
sys.path.insert(0, os.environ.get('SAILS_PATH', _os.environ.get('SAILS_PATH', _os.path.join(_R, '..', 'sails'))))
from sails.compute import compute_field
import cypari2
pari = cypari2.Pari()
def coeffs_of(polmod):
    l = pari.lift(polmod); return [Fraction(int(pari.numerator(c)), int(pari.denominator(c))) for c in pari.Vecrev(l, 3)]
def run(coeffs, nchar=40):
    res = compute_field(coeffs, tp_only=True); rec = res.record(); K = res.K; nf = K.nf
    ind = [x for _, x in rec['orthants'][0]['indecomposables']]
    units = [pari(1)]
    for t in rec['tpfu']:
        g = pari.nfbasistoalg(nf, pari.Col(list(t))); units = units + [w*g for w in units]
    allel = [pari.nfbasistoalg(nf, pari.Col(list(x)))*w for x in ind for w in units]
    cf = [coeffs_of(e) for e in allel]
    fc = [int(c) for c in pari.Vecrev(pari('(nf)->nf.pol')(nf))]
    den = 1
    for c in cf:
        for q in c: den = den*q.denominator // __import__('math').gcd(den, q.denominator)
    chars = []; p = 3
    while len(chars) < nchar:
        p = int(pari.nextprime(p+1))
        if den % p == 0 or rec['disc'] % p == 0: continue
        for r in range(p):
            if sum(fc[i]*pow(r, i, p) for i in range(4)) % p: continue
            vals = [sum((q.numerator*pow(q.denominator, -1, p) % p)*pow(r, i, p) for i, q in enumerate(c)) % p for c in cf]
            if all(vals): chars.append([pow(v, (p-1)//2, p) == 1 for v in vals])
    sigs = {}
    for i in range(len(allel)): sigs.setdefault(tuple(ch[i] for ch in chars), []).append(i)
    Y = pari.varhigher('Y'); ncls = 0; tests = 0
    for idx in sigs.values():
        reps = []
        for i in idx:
            new = True
            for j in reps:
                tests += 1
                if len(pari.nfroots(nf, Y**2 - allel[i]*allel[j])) > 0: new = False; break
            if new: reps.append(i)
        ncls += len(reps)
    return dict(disc=rec['disc'], R=round(float(rec['regulator']), 4), iota=len(ind), nunits=len(units),
                F=rec['orthants'][0]['num_facets'], kappa=ncls, nsig=len(sigs), tests=tests)
if __name__ == '__main__':
    rows = [json.loads(l) for l in open(sys.argv[1])][int(sys.argv[2]):int(sys.argv[2])+int(sys.argv[3])]
    for r in rows:
        out = run(r['coeffs']); out['label'] = r.get('label'); print(json.dumps(out), flush=True)
