"""Decide S(K,2) == kappa_sq(K) exactly (kappa_sq >= 3), by a restricted R1 search.
Completeness (Theorem A + R1 Theorem 1): an M with s_sq(M) = kappa >= 3 represents no unit,
and represents chosen classes Ca, Cb; rescaling by units gives a frame (alpha, beta, b) with
alpha, beta NON-UNIT reps (mod (O^x)^2) in Ca, Cb; M lies in a maximal integral overlattice
of L_f and s_sq is monotone.  So: S == kappa iff some maximal overlattice of such a frame
has s_sq == kappa."""
import sys, json, time
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from complete import FieldData, DiscModule, admissible_b, _canon, evaluate
from rqf import cf_quadratic

def kappa_test(D, fd=None, verbose=False):
    t0 = time.time()
    fd = fd or FieldData(D)
    ar = fd.ar
    kappa = len(fd.class_reps)
    P, Q = (1, 2) if D % 4 == 1 else (0, 1)
    s = len(cf_quadratic(P, Q, D)[1])
    res = dict(D=D, s=s, kappa=kappa)
    if kappa <= 2:
        res.update(eq=True, reason='kappa<=2'); return res
    cap = 2 * s + (2 if s % 2 else 0)
    if kappa > cap:
        res.update(eq=False, reason='kappa>cap'); return res
    nonunit = {}
    for i, r in enumerate(fd.reps):
        if r.norm() != 1:
            nonunit.setdefault(fd.class_of[i], []).append(i)
    if len(nonunit) < kappa:
        res.update(eq=False, reason='class without non-unit rep'); return res
    cls = sorted(nonunit, key=lambda c: len(nonunit[c]))
    ca, cb = cls[0], cls[1]
    nfr = nlat = 0
    best = 0
    for i in nonunit[ca]:
        for j in nonunit[cb]:
            al, be = fd.reps[i], fd.reps[j]
            seen = set()
            for b in admissible_b(fd, al, be):
                key = _canon(fd, i, j, b)
                if key in seen: continue
                seen.add(key)
                nfr += 1
                A = DiscModule(ar, ar.from_qf(al), ar.from_qf(b), ar.from_qf(be))
                G = [[al, b], [b, be]]
                for Pm, gens, m in A.isotropic_submodules():
                    if not m: continue
                    nlat += 1
                    n, cl, pe, basis = evaluate(fd, G, gens)
                    if n > best: best = n
                    if n == kappa:
                        res.update(eq=True, reason='witness', frame=[str(al), str(be), str(b)],
                                   gens=[list(g) for g in gens], per_edge=pe, frames=nfr,
                                   lattices=nlat, sec=round(time.time()-t0, 1))
                        return res
    res.update(eq=False, reason='search', best_restricted=best, frames=nfr, lattices=nlat,
               sec=round(time.time()-t0, 1))
    return res

if __name__ == '__main__':
    out = sys.argv[1]
    Ds = [int(x) for x in sys.argv[2:]]
    for D in Ds:
        r = kappa_test(D)
        with open(out, 'a') as f: f.write(json.dumps(r) + '\n')
        print(r, flush=True)
