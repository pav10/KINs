"""R20 (docs/28_R20.md): simplest-cubic tiling, s = 6 ternary window bound, odd-shape conic identities, quintic certificate."""
import os, sys, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R20 = os.path.join(ROOT, "scripts", "r20")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R20, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_simplest_cubic_tiling_dets():
    """Thm T (28b): both triangle determinants negative for every a (symbolic)."""
    pytest.importorskip("sympy")
    out = _run("cubic", "symcheck.py")
    assert "det U00 (ccw (0,0),(1,0),(0,1)): -2" in out and "-a**2 - 3*a - 3" in out and "[0, 0, 0]" in out


def test_simplest_cubic_lower_bound_a4():
    """28b: three T1 = 1 values in distinct square classes at a = 4 (referee check)."""
    pytest.importorskip("cypari2")
    out = _run(os.path.join("referee", "cubic"), "ex.py")
    assert out.strip().startswith("(3,")


def test_ternary_no_eight_point_window():
    """Thm X (28c): u1 = infinity superset model has no 8-point window for u2 <= 3, u3 <= 8."""
    out = _run("ternary", "m8.py", "3", "1", "8")
    lines = [l for l in out.splitlines() if "hits8" in l]
    assert len(lines) == 24 and all(l.endswith("hits8 []") for l in lines)


def test_odd_conic_discriminant():
    """Lemma P1 (28d): disc_k = e * l_P^2, independent of r."""
    pytest.importorskip("sympy")
    out = _run("odd", "sym.py")
    assert "9 9 1 0 [] disc= 85*V**2*(V - 9)**2" in out and "9 9 1 1 [] disc= 85*V**2*(V - 9)**2" in out


def test_quintic_certificate_m11():
    """28a: independent exact certificate, N_2 >= 10 for a totally real quintic (m = 11)."""
    pytest.importorskip("cypari2")
    out = _run(os.path.join("referee", "quintic"), "ind5.py", "11", "2670", "-5914", "3245", "7")
    assert "indecomposable k: [-4, -3, -2, -1, 0, 1, 2, 3, 4, 5]" in out and "same-class pairs: []" in out
