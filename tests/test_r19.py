"""R19 (docs/27_R19.md): quartic N_2 unbounded (cert19), Pareto ceiling (degree-2 test), odd-shape mirror identities,
Lemma F' integrality (any Clifford order), plus the rank-3 checks."""
import os, sys, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R19 = os.path.join(ROOT, "scripts", "r19")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R19, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_quartic_cert_m61():
    """Thm Q1-Q5 (27a): m = 61, t = 1: d_K = tA^2B^2C, J = J', certified N_2 >= 59 (no enumeration)."""
    pytest.importorskip("cypari2")
    out = _run("quartic", "cert19.py", "61", "1", "--nf")
    assert "N_2(K) >= 59" in out and "J == J': True" in out and "d_K == tA^2B^2C: True" in out


def test_pareto_ceiling_degree2():
    """Thm P (27b) in degree 2, r = 1: cluster sizes and counts below the bound for squarefree D < 100."""
    out = _run(os.path.join("referee", "cbound"), "deg2.py", "100")
    line = [l for l in out.splitlines() if l.startswith("fields")][-1]
    assert float(line.split("= ")[1].split()[0]) < 1 and "max cluster = 2" in line


def test_odd_mirror_identities():
    """Lemma 1.1 (27d): mirror involution identities I1-I4."""
    out = _run("odd", "hident.py")
    assert "False" not in out and out.count("True") >= 4


def test_lemma_Fprime_integrality():
    """Lemma F' (27e): r is a positive integer for every (lattice, k) pair tested."""
    out = _run("genus", "fp.py", "200", "40")
    assert "non-integral r: 0" in out


def test_lemma_11_local_generator():
    """Lemma 1.1 (27e, referee): N_{E/K}(A O_E) = ideal of Q-values, random O-lattices, D < 30 (PARI)."""
    pytest.importorskip("cypari2")
    out = _run(os.path.join("referee", "genus"), "f1drv.py", "30", "5", "1")
    assert "bad 0" in out


def test_ternary_s6_obstruction_D4129882():
    """Cor F1 (27c): complete rank-3 search at D = 4129882 (shape (4,1,2)): best 5 per 3-valued edge, 0 skipped,
    so S(K,3) <= 12 = 2s < 2s + 1 (C77)."""
    out = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "r18", "ternary", "batch.py"), "10", "4129882"],
                         capture_output=True, text=True, timeout=900).stdout
    assert "best 5 2s+1= 13 skipped 0" in out


def test_ternary_s6_twist_frames():
    """Prop M (27c): the E2-frame Gram identity for the R18 s = 6 rank-one twists at four fields."""
    out = _run("ternary", "chkg.py")
    assert out.count("True") == 4 and "False" not in out
