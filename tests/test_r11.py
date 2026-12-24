"""R11 (docs/19_R11.md): multi-edge structure (S = 2s at s = 4), Thomas N_2 in [10, 32], general sporadic
scheme, non-classical s = 1 theory and constants, 12 values at Q_E = 2 (infinite family, S_nc = 24)."""
import os, sys, json, subprocess
import pytest
HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
R11 = os.path.join(ROOT, "scripts", "r11")
DATA = os.path.join(ROOT, "data", "r11")


def _records(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip().startswith("{")]


def _run(sub, script, *args, timeout=600):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R11, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_thomas_N2_exceeds_8():
    """Theorem 19.5: pure-integer certificates of N_2(K_a) >= 9 (a = 14, 19, 26) and >= 10 (a = 34, 43)."""
    for a, n in ((14, 9), (19, 9), (26, 9), (34, 10), (43, 10)):
        out = _run("thomas", "cert_ec.py", os.path.join(DATA, f"cert{a}.json"))
        r = json.loads(out.strip().split("\n")[-1])
        assert r["a"] == a and r["n_values"] == n
        assert r["module"] and r["classical"] and r["posdef"] and r["vectors_ok"]
        assert r["distinct_square_classes"] and r["Q_R_squarefree"]


def test_thomas_lemma_and_rectangle_identity():
    """Lemma 19.3 (brute force a = 3..9) and the rectangle identity of Theorem 19.6 (sympy)."""
    assert "OK" in _run("thomas", "lemmaA.py").strip().split("\n")[-1]
    pytest.importorskip("sympy")
    assert _run("thomas", "symB.py").strip().split("\n")[-1].count(": 0") == 3


def test_edges_S_equals_2s_at_s4():
    """Theorem 19.2 data: S_2 = 8 = 2s at the six s = 4 fields; model re-run at D = 1705."""
    sc = {r["D"]: r["S2"] for r in _records(os.path.join(DATA, "edges_s4_scan.jsonl"))}
    for D in (1393, 1705, 6285, 9430, 21073, 25955):
        assert sc[D] == 8
    assert max(sc.values()) == 8
    sys.path.insert(0, os.path.join(R11, "edges"))
    import edgemodel
    assert edgemodel.run(1705)[0]["S2"] == 8


def test_edges_vertex_sharing_bound():
    """Theorem 19.1(b): S <= s + (1/2) sum min(u_E - 1, 2) on the s = 4 scan (all u equal there)."""
    for r in _records(os.path.join(DATA, "edges_s4_scan.jsonl")):
        u = r["u"][0]
        assert r["S2"] <= 4 + 2 * min(u - 1, 2), r["D"]


def test_sporadic_scheme():
    """Theorem 19.7: symbolic identities (n = 2, 3) and the 57-field sweep (kappa = 4, N(eps) = +1)."""
    pytest.importorskip("sympy")
    out = _run("sporadic", "sym_scheme.py", "3")
    assert "True" in out and "False" not in out
    sw = _records(os.path.join(DATA, "sporadic_sweep.jsonl"))
    assert len(sw) >= 50 and all(r["kappa"] == 4 and r["Neps"] == 1 and r["rec_ok"] for r in sw)


def test_noncl_s1_exact():
    """Theorem 19.9: S_nc for s = 1: <= 12 (m even), <= 10 (m odd), <= 6 if m odd and 5 does not divide D;
    S_nc >= S; S_nc = 12 at D = 362 (re-certified) and 10 at D = 5045."""
    rs = _records(os.path.join(DATA, "noncl_s1_exact.jsonl"))
    assert len(rs) == 201
    for r in rs:
        m, D, S = r["m"], r["D"], r["S_nc"]
        assert S >= r["S_cl"]
        assert S <= (12 if m % 2 == 0 else 10)
        if m % 2 == 1 and D % 5:
            assert S <= 6, D
    by = {r["D"]: r["S_nc"] for r in rs}
    assert by[362] == 12 and by[5045] == 10
    r = json.loads(_run("noncl_s1", "cert362.py", "38").strip().split("\n")[-1])
    assert r["values"] == 12 and r["classes"] == 12


def test_noncl_q2_family():
    """Theorems 19.11-19.12: F1 (D = 100 t^2 + 2): 12 values on each Q_E = 2 edge, 24 classes."""
    r = json.loads(_run("noncl_q2", "cert.py", "4902", "1,1,0", "1,7,49", "1", "full").strip().split("\n")[-1])
    assert r["full_per_edge"] == [12, 12] and r["full_classes"] == 24
    assert all(not e["classical"] for e in r["per_edge"])
    assert "[(3, (12, 12, 22))]" in _run("noncl_q2", "famcheck.py", "200")
