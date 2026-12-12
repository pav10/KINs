"""R8 (docs/16_R8.md): the p-rank per-edge lemma (S(K,2) <= 2s / 2s+2), t_3 = infinity via the
subfamily b = 2a+3 of Thomas's family, and Lemma B1 (no collisions)."""
import os, sys, json
import pytest
HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
DATA = os.path.join(HERE, "..", "data")


def _records(name):
    with open(os.path.join(DATA, name)) as f:
        return [json.loads(l) for l in f if l.strip()]


def test_S_at_most_2s():
    """Corollary 16.2: S(K,2) <= 2s (s even), <= 2s + 2 (s odd); per non-unit edge <= 2 values."""
    for name in ("complete_S.jsonl", "complete_S_long.jsonl"):
        for r in _records(name):
            assert r["S"] <= 2 * r["s"] + (2 if r["s"] % 2 else 0), r["D"]
    for r in _records("edge_stats.jsonl"):
        if r["s"] % 2 == 0:
            assert r["max_vals"] <= 2, r["D"]
    eq = sorted(r["D"] for r in _records("complete_S.jsonl") if r["S"] == 2 * r["s"] + (2 if r["s"] % 2 else 0))
    assert {38, 51, 66, 82, 83, 93} <= set(eq)


def test_thomas_2a3_monogenic():
    """Lemmas 16.4-16.5: f = x(x-a)(x-2a-3) - 1 has disc Q^2 R and Z[rho] = O_K when Q, R are squarefree."""
    pari = pytest.importorskip("cypari2").Pari()
    for a in range(3, 120):
        Q, R = a * a + 3 * a + 3, 4 * a * a + 12 * a - 15
        f = pari(f"x*(x-{a})*(x-{2 * a + 3})-1")
        assert pari.poldisc(f) == Q * Q * R
        assert pari.subst(f, "x", pari(f"y+{a + 1}")) == pari(f"y^3-{Q}*y-{Q}")
        if pari.issquarefree(Q) and pari.issquarefree(R):
            assert abs(int(pari.nfinit(f)[3])) == 1, a


def test_thomas_2a3_min_trace():
    """Theorem 16.6 on small members: alpha = 1 + (a-1)(a+2-psi) has m_{O_K}(alpha) = a."""
    pytest.importorskip("cypari2")
    try:
        R7 = __import__("r7_cubic")
    except ImportError:
        pytest.skip("sails not available")
    pari = R7.pari
    for a in (3, 4, 5, 6, 8):
        pol = pari.Pol(list(reversed(R7.thomas(a, 2 * a + 3))))
        assert abs(int(pari.nfinit(pol)[3])) == 1
        O = R7.Order(pol, list(pari.nfbasis(pol)))
        rho = pari.Mod(pari("x"), pol)
        alpha = 1 + (a - 1) * (2 * a + 3 - rho)
        assert O.min_trace(alpha, t0=a)[0] == a
        assert R7.box_indecomposable(O, alpha)[0]
