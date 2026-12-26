"""R18 (docs/26_R18.md): cubic N_2 >> log d_K (line family), quartic run lattice, cubic upper bound (Euler audit),
rank r at s = 4, odd-period Conjecture G certificate, genus lemmas."""
import os, sys, json, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R18 = os.path.join(ROOT, "scripts", "r18")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R18, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_cubic_line_family_m17():
    """Thm 4.1 family (26a): m = 17, j = 7187: D squarefree, run [-8, 7], 16 distinct classes."""
    pytest.importorskip("cypari2")
    pytest.importorskip("mpmath")
    out = _run("cubic", "cert18.py", "17", "4")
    assert "distinct square classes >= 16" in out


def test_quartic_run_m11():
    """Degree 4 twisted run lattice at m = 11: run [-5, 5]; mirror pairs are not square classes."""
    pytest.importorskip("cypari2")
    out = _run("cubic", "deg4.py", "11", "2")
    assert "k in [-5,5] (11 values)" in out and "J cap plane = Z+Z psi: True" in out
    out = _run("cubic", "mirror.py", "11", "2")
    assert "square in K: True" not in out and out.count("square in K: False") == 5


def test_cubic_euler_audit():
    """Lemma 1 (26b): V - E + F = 0 on the sail torus, every edge in 2 facets, F <= 2V (sails, read-only)."""
    pytest.importorskip("cypari2")
    sp = os.environ.get("SAILS_PATH", os.path.join(ROOT, "..", "sails"))
    if not os.path.isdir(os.path.join(sp, "sails")):
        pytest.skip("sails not available")
    out = _run(os.path.join("referee", "cbound"), "aud.py", "1", "3")
    rows = [json.loads(l) for l in out.strip().splitlines()]
    assert rows and all(r["euler"] == 0 and r["edge_inc_not2"] == 0 and r["F_le_2V"] for r in rows)
    assert all(r["Nv_over_sqrtd"] <= 1 for r in rows)


def test_ternary_s4_family():
    """Thm E (26c): q = 14, v = (1,2,3), k = 2: D = 54318, s = 4, unimodular ternary with 12 = 3s classes."""
    out = _run("ternary", "cert4.py", "14", "(1,2,3)", "2")
    assert "D 54318" in out and "s 4 classes 12" in out and "OK" in out


def test_odd_conjecture_G_certificate():
    """Thm G' (26d): every proof step on all palindromes of half-length 3 with entries <= 5; max G2 - c = 1."""
    out = _run("odd", "gcert.py", "exh", "3", "5")
    assert "palindromes 125 frames 4964 max(G2-c) 1 all assertions passed" in out


def test_genus_lemma_Y0():
    """Lemma Y0 (26e) on squarefree D = 3 mod 4 with (H), D < 1000: no violations."""
    out = _run("genus", "c0.py", "1000")
    assert "violations 0" in out
