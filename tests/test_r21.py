"""R21 (docs/29_R21.md): cubic regulator lower bound, non-split s = 6 windows, odd-s Pell reduction / pellsolve gap,
unconditional D^{3/8} (vacuous check), quintic family."""
import os, sys, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R21 = os.path.join(ROOT, "scripts", "r21")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R21, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_cubic_regulator_lemma_C():
    """Lemma C (29b): R >= log^2(d/64)/48 holds with margin on all stored cubic fields."""
    out = _run("cubic", "lemc.py")
    rows = [l for l in out.splitlines() if "min R/LemmaC" in l]
    assert len(rows) == 2 and all(float(l.split("min R/LemmaC =")[1].split()[0]) > 1 for l in rows)


def test_nonsplit_window_331():
    """Theorem N (29c): non-split (3,3,1) seven-point window at D = 78642363."""
    out = _run("ternary", "evalB1.py", "78642363", "[[2,0,1],[0,3,-4],[1,-4,6]]")
    assert "classes 7 per-edge [3, 3, 1, 0, 0, 0]" in out


def test_pellsolve_misses_admissible_point():
    """29d: admissible Pell point t = 3563049 (P = (9,10,10,9)) missed by scripts/r16/odd/pellsolve.py (C88)."""
    pytest.importorskip("cypari2")
    out = _run(os.path.join("referee", "odd"), "v1.py")
    assert "found? False" in out and "(426, 3563049, 1)" in out


def test_odd_s5_overlattice():
    """29d: s = 5 Prop 4.1 overlattice at D = 12695319742745 with 8 classes."""
    pytest.importorskip("cypari2")
    out = _run("odd", "cert.py", "t1b.jsonl")
    assert '"classes": 8' in out and '"unimodular": true' in out and '"sqfree": true' in out


def test_lemma_CS_consistency():
    """Lemma CS (29e): C C-bar in iota(Cl K) and A_C(X)^2 <= sum tau on 8 CM fields (GRH-conditional class groups)."""
    pytest.importorskip("cypari2")
    out = _run("genus", "cs.py")
    rows = [l for l in out.splitlines() if "ok(1)" in l]
    assert len(rows) == 8 and all("ok(1) True" in l for l in rows)


def test_quintic_root_pattern():
    """Lemma 2 (29a): exact interval certificate of the root pattern for all odd m >= 11."""
    out = _run("quintic", "rootcert.py", "89", "43/100", "55/100", "240")
    assert "all sign conditions hold: True" in out and "True True True" in out


def test_quintic_cert_m17():
    """Theorem 4 (29a): certificate at m = 17, t = 782: N_2 >= 13."""
    pytest.importorskip("cypari2")
    out = _run("quintic", "cert21.py", "17", "782")
    assert "N_2(K) >= 13" in out and "pairs failing norm test: []" in out
