import os
"""Check Lemma C.2: for every maximal R1 lattice and edge E, the discriminant group of (M,T_E)
contains (Z/Q_E)^2, i.e. the two largest invariant factors of the T_E Gram are divisible by Q_E;
and det = Q_E^2 N(vM).  Usage: snfcheck.py D1 D2 ..."""
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src"))
import cypari2; pari = cypari2.Pari()
from complete import FieldData, frames, DiscModule, overlattice_basis
from lattice import edge_deltas, Bform
for D in map(int, sys.argv[1:]):
    fd = FieldData(D); ar = fd.ar; Delta = D if D % 4 == 1 else 4 * D
    dls = edge_deltas(D); Qs = [int(abs(d.norm()) * Delta) for d in dls]
    n = bad = 0
    for key, al, be, b in frames(fd):
        A = DiscModule(ar, ar.from_qf(al), ar.from_qf(b), ar.from_qf(be))
        G = [[al, b], [b, be]]
        for _, gens, m in A.isotropic_submodules():
            if not m: continue
            basis = overlattice_basis(fd, G, gens); n += 1
            dets = set()
            for dlt, Q in zip(dls, Qs):
                Td = [[int((dlt * Bform(G, basis[a], basis[c])).trace()) for c in range(4)] for a in range(4)]
                snf = [int(x) for x in pari.matsnf(pari.matrix(4, 4, sum(Td, [])))]  # descending
                if snf[0] % Q or snf[1] % Q: bad += 1
                det = snf[0] * snf[1] * snf[2] * snf[3]
                assert det % (Q * Q) == 0; dets.add(det // (Q * Q))
            assert len(dets) == 1, dets          # N(vM) independent of the edge
    print(D, "lattices", n, "violations", bad, flush=True)
