"""Unconditional check of (M) and (N) for F_n = n(x^2-ax-1)(x-t)+c1x+c0 (default family (1,1,2,-1)).
(M): nfdisc(h0) with an explicitly supplied prime list, each prime proven by isprime (APRCL); compared to disc F.
(N): bnfisprincipal(flag 5) compact generator g = prod g_i^{e_i} and compact units from bnfunits; the ideal
     equality g O_K = (psi - t) O_K and unit-ness are checked by exact valuations at every prime in the
     support; signs at the three real places by rational-interval evaluation (aud.isolate).  No GRH:
     only explicit elements are certified; bnf data is used solely as a source of candidates."""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from aud import pari, poly, isolate, iadd, isc, imul
import cypari2

def run(n, a=1, t=1, c1=2, c0=-1):
    cf = poly(n, a, t, c1, c0)
    g = pari(f'{n}*(x^2-{a}*x-1)*(x-{t})+{c1}*x+{c0}')
    assert pari.polisirreducible(g)
    h0 = pari.Pol(pari.subst(g, 'x', pari('x')/n)*n**2)    # monic, root n*psi
    dF = int(pari.poldisc(g))
    dh = int(pari.poldisc(h0))
    fa = pari.factor(dh)
    ps = [int(p) for p in fa[0]]
    assert all(bool(pari.isprime(p)) for p in ps)          # proven primality
    dK = int(pari.nfdisc([h0, ps]))
    M = (dK == dF)
    print('n', n, 'disc F', dF, 'd_K', dK, '(M)', M, 'primes of disc F', [p for p in ps if dF % p == 0])
    nf = pari.nfinit([h0, ps])
    bnf = None
    for prec in (128, 256, 512, 1024):
        try: bnf = pari.bnfinit(nf, 1, precision=prec); break
        except cypari2.PariError as e: print('bnfinit fail', prec, e)
    L = pari.idealhnf(nf, pari(f'x/{n}-{t}'))
    pr = pari.bnfisprincipal(bnf, L, 5)
    assert all(int(c) == 0 for c in pr[0]), 'not principal (GRH-conditional statement)'
    def famat(fm):
        if str(pari.type(fm)) == 't_MAT':
            return [(fm[i, 0], int(fm[i, 1])) for i in range(int(pari.matsize(fm)[0]))]
        return [(fm, 1)]
    gen = famat(pr[1])
    U = pari.bnfunits(bnf)[0]
    units = [famat(U[i]) for i in range(len(U) - 1)]   # last entry = torsion
    # supports
    def primes_of(el):
        c = pari.nfalgtobasis(nf, el)
        d = pari.denominator(pari.content(c))
        N = pari.norm(pari.nfbasistoalg(nf, c*d))
        s = set()
        for x in (pari.numerator(N), d):
            if abs(int(x)) > 1: s |= {int(p) for p in pari.factor(abs(int(x)))[0]}
        return s
    allel = [e for e, _ in gen] + [e for u in units for e, _ in u]
    P = {p for el in allel for p in primes_of(el)} | {int(p) for p in pari.factor(n)[0]}
    for p in P: assert bool(pari.isprime(p))
    prs = [pr_ for p in P for pr_ in pari.idealprimedec(nf, p)]
    def vals(fm): return [sum(e*int(pari.nfeltval(nf, el, Q)) for el, e in fm) for Q in prs]
    vL = [int(pari.idealval(nf, L, Q)) for Q in prs]
    # primes outside P: g_i are P-units by construction of P (all primes dividing their norms are in P), L too
    assert vals(gen) == vL, 'generator ideal mismatch'
    for u in units: assert all(v == 0 for v in vals(u)), 'not a unit'
    # signs: roots of h0 are n*psi_j
    R = isolate(cf, Fr(1, 10**100))
    Rh = [isc(n, r) for r in R]
    def sgn_el(el):
        pol = pari.lift(pari.nfbasistoalg(nf, el)) if str(pari.type(el)) == 't_COL' else pari(el)
        cs = [Fr(int(pari.numerator(c)), int(pari.denominator(c))) for c in pari.Vecrev(pari.Pol(pol, 'x'))] if str(pari.type(pol)) == 't_POL' else [Fr(int(pari.numerator(pol)), int(pari.denominator(pol)))]
        out = []
        for r in Rh:
            v = (Fr(0), Fr(0)); pw = (Fr(1), Fr(1))
            for c in cs:
                v = iadd(v, isc(c, pw)); pw = imul(pw, r)
            assert v[0] > 0 or v[1] < 0, 'sign undecided'
            out.append(1 if v[0] > 0 else -1)
        return out
    def sgn(fm):
        s = [1, 1, 1]
        for el, e in fm:
            if e % 2:
                se = sgn_el(el); s = [x*y for x, y in zip(s, se)]
        return s
    sg = sgn(gen); su = [sgn(u) for u in units] + [[-1, -1, -1]]
    import itertools
    ok = None
    for es in itertools.product([0, 1], repeat=len(su)):
        s = sg[:]
        for e, v in zip(es, su):
            if e: s = [x*y for x, y in zip(s, v)]
        if s == [1, 1, 1]: ok = es; break
    print('  gen signs', sg, 'unit signs', su, '=> beta >> 0 :', ok is not None, ok,
          '| compact sizes', len(gen), [len(u) for u in units], 'max|e|', max(abs(e) for _, e in gen))
    return M, ok is not None

if __name__ == '__main__':
    for s in sys.argv[1:]: run(int(s))
