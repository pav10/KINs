"""R1 adapted to NON-CLASSICAL integral binary lattices: Q(M) in O, 2B(M,M) in O.
S_nc(K,2) = max s_sq(M).  Same proof as docs/09 Thm 1 with:
  frames (alpha, beta, b), b in (1/2)O, alpha*beta - b^2 >> 0;
  (M, 2B) classical-integral, so M in L^{#,2B}; Q-integral overlattices <-> q-isotropic
  O-submodules of A = O^2/G'O^2 (G' = 2G), q(x) = Q(x) mod O."""
import sys, time, json
sys.path.insert(0, __import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..', '..', 'src'))
from fractions import Fraction as F
from rqf import QF, same_square_class
from complete import (FieldData, DiscModule, admissible_b, _canon, _galois, overlattice_basis,
                      steinitz_ideal, is_principal, _contains)
from lattice import edge_deltas, enum_short_reduced, vec_value, Bform


class NCDisc(DiscModule):
    """DiscModule of (L, 2B) with the quadratic refinement q = Q mod O."""
    def q_zero(self, y):
        m, ar = self.ar.mul, self.ar
        y1, y2 = (y[0], y[1]), (y[2], y[3])
        z1 = ar.sub(m(self.be, y1), m(self.b, y2))
        z2 = ar.sub(m(self.al, y2), m(self.b, y1))
        z1, z2 = m(self.detc, z1), m(self.detc, z2)
        p = ar.add(m(y1, z1), m(y2, z2))       # = N * y^T G'^{-1} y = N * 2Q(x)
        return p[0] % (2 * self.N) == 0 and p[1] % (2 * self.N) == 0

    def _isotropic_part(self, elems):
        iso = [y for y in elems if y != self.zero and self.q_zero(y)]
        start = frozenset([self.zero])
        stack = [(start, [])]
        seen = {start}
        result = []
        while stack:
            S, gens = stack.pop()
            gw = [self.dual_vec(g) for g in gens]
            cands = [x for x in iso if x not in S and all(self.pair_zero(x, w) for w in gw)]
            result.append((S, gens, not cands))
            for x in cands:
                C = self.cyclic(x)
                S2 = frozenset(self.add(s, c) for s in S for c in C)
                if S2 not in seen:
                    seen.add(S2)
                    stack.append((S2, gens + [x]))
        return result


def nc_frames(fd, galois=True):
    R = fd.reps
    two = QF(fd.D, 2)
    for i in range(len(R)):
        for j in range(i + 1, len(R)):
            if fd.class_of[i] == fd.class_of[j]:
                continue
            al, be = R[i], R[j]
            seen = set()
            for b2 in admissible_b(fd, al * two, be * two):     # b2 = 2b in O
                key = _canon(fd, i, j, b2)
                if key in seen:
                    continue
                seen.add(key)
                if galois and _galois(fd, i, j, b2) < key:
                    continue
                yield key, al, be, b2


def edge_roots(D, G, G2, basis):
    """per edge rep: list of distinct values Q(v) over roots of (M, Tr(delta 2B))."""
    out = []
    for dlt in edge_deltas(D):
        T2 = [[(dlt * Bform(G2, basis[a], basis[b])).trace() for b in range(4)] for a in range(4)]
        assert all(t.denominator == 1 for r in T2 for t in r)
        T2 = [[int(t) for t in r] for r in T2]
        assert all(T2[i][i] % 2 == 0 for i in range(4))
        vals = []
        nroots = 0
        for nv, vv in enum_short_reduced(T2, 2):
            nroots += 1
            val = vec_value(D, G, basis, vv)
            assert (dlt * val).trace() == 1
            if val not in vals:
                vals.append(val)
        out.append((vals, nroots))
    return out


def classes_of(vals):
    reps = []
    for v in vals:
        if not any(same_square_class(v, r) for r in reps):
            reps.append(v)
    return reps


def nc_S(D, free_too=True, verbose=False):
    t0 = time.time()
    fd = FieldData(D)
    ar = fd.ar
    two = QF(D, 2)
    half = F(1, 2)
    best, best_rec, best_free, best_free_rec = 1, None, 1, None
    edge_max = [0] * len(edge_deltas(D))      # max distinct values per edge rep
    edge_rootmax = [0] * len(edge_deltas(D))
    nfr = nlat = 0
    hist = {}
    for key, al, be, b2 in nc_frames(fd):
        nfr += 1
        A = NCDisc(ar, ar.from_qf(al * two), ar.from_qf(b2), ar.from_qf(be * two))
        G2 = [[al * two, b2], [b2, be * two]]
        G = [[al, b2 * half], [b2 * half, be]]
        subs = A.isotropic_submodules()
        cache = {}
        def ev(P, gens):
            if P not in cache:
                basis = overlattice_basis(fd, G2, gens)
                er = edge_roots(D, G, G2, basis)
                allv = [v for vals, _ in er for v in vals]
                cl = classes_of(allv)
                cache[P] = (len(cl), er, basis)
            return cache[P]
        for P, gens, m in subs:
            if not m:
                continue
            nlat += 1
            n, er, basis = ev(P, gens)
            hist[n] = hist.get(n, 0) + 1
            for k, (vals, nr) in enumerate(er):
                edge_max[k] = max(edge_max[k], len(vals))
                edge_rootmax[k] = max(edge_rootmax[k], nr)
            classical = all((Bform(G, x, y)).is_integral() for x in basis for y in basis)
            if n > best:
                best = n
                best_rec = dict(frame=[str(al), str(be), str(b2 * half)], gens=[list(g) for g in gens],
                                s_sq=n, per_edge=[len(v) for v, _ in er],
                                roots=[r for _, r in er], classical=classical,
                                basis=[[str(x[0]), str(x[1])] for x in basis])
        if free_too:
            free = [(P, gens, m) for P, gens, m in subs
                    if is_principal(fd, steinitz_ideal(fd, G2, overlattice_basis(fd, G2, gens)))]
            for P, gens, m in free:
                if any(Q != P and _contains(Q, P) for Q, _, _ in free):
                    continue
                n, er, basis = ev(P, gens)
                if n > best_free:
                    best_free = n
                    best_free_rec = dict(frame=[str(al), str(be), str(b2 * half)], gens=[list(g) for g in gens],
                                         s_sq=n, per_edge=[len(v) for v, _ in er])
    return dict(D=D, frames=nfr, lattices=nlat, S_nc=best, S_nc_free=best_free,
                edge_max=edge_max, edge_rootpairs_max=edge_rootmax, hist=hist,
                best=best_rec, best_free=best_free_rec, sec=round(time.time() - t0, 1))


if __name__ == '__main__':
    for D in [int(x) for x in sys.argv[1:]]:
        r = nc_S(D)
        print(json.dumps(r), flush=True)


def edge_info(D):
    """(Q_E, u_E) per edge rep in edge_deltas order."""
    Delta = D if D % 4 == 1 else 4 * D
    out = []
    from indec import cf_list
    for dlt in edge_deltas(D):
        Q = abs(dlt.norm()) * Delta
        out.append(int(Q))
    return out
