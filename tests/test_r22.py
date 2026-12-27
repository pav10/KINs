"""R22 (docs/30_R22.md): quintic index > 1 certificate, run bounds, s = 6 non-split certificate, Lemma T(iv),
Case A inputs for D = 1 mod 4."""
import os, sys, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R22 = os.path.join(ROOT, "scripts", "r22")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R22, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_quintic_index3_certificate():
    """Theorem 4' (30a): m = 17, t = 689, index 3: N_2 >= 13."""
    pytest.importorskip("cypari2")
    out = _run("quintic", "certidx.py", "17", "689")
    assert "2550409/3" in out and "N_2 >= 13" in out


def test_run_bounds():
    """Cor R1 (30b): run bounds on the R18 line family."""
    out = _run("cubic", "rho.py")
    assert "m=23:" in out and "run bound 302.0" in out and "certified run 22" in out


def test_nonsplit_field_le13():
    """30c: no gluable pair at D = 78642363 (non-split windows only), so S(K,3) <= 13."""
    pytest.importorskip("cypari2")
    d = os.path.join(R22, "ternary")
    try:
        out1 = _run("ternary", "cfg.py", "78642363", "18", "1", "7")
        assert "total 9" in out1
        out2 = _run("ternary", "pairs.py", "cfg_78642363.pkl")
        assert "isometric pairs 0" in out2
    finally:
        p = os.path.join(d, "cfg_78642363.pkl")
        if os.path.exists(p):
            os.remove(p)


def test_lemma_T_iv_symbolic():
    """Lemma T(iv) (30d): A_r = m + Tr(kappa tau^{2r+2}) symbolically for r = 0, 1, 2."""
    pytest.importorskip("sympy")
    out = _run(os.path.join("referee", "odd"), "symT.py")
    assert out.count("= 0") >= 3


def test_caseA_D1mod4():
    """Thm U* (30e): Case A inputs (I1')-(I3'), W', R', E' for squarefree D = 1 mod 4 < 3000."""
    out = _run("genus", "d1.py", "3000")
    assert "violations 0" in out


def test_brute_indecomposables_D1mod4():
    """30e referee: brute-force indecomposables equal the beta_{j,t} set (D = 1 mod 4 < 400)."""
    out = _run(os.path.join("referee", "genus"), "indep.py", "400", "3000")
    assert "violations 0" in out
