"""R23 (docs/31_R23.md): Lemma M, off-orbit run-lattice values, Thm Sigma6 per-pair analysis, Lemma tau, Prop A, Thm C."""
import os, sys, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R23 = os.path.join(ROOT, "scripts", "r23")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R23, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_lemma_M():
    """31a Lemma M: monotonicity/sign pattern and Delta_kl != 0 for odd m <= 401."""
    out = _run("quintic", "mono.py")
    assert "all asserts pass" in out and "Delta=0 pairs among all k!=0: 0" in out


def test_offorbit_witnesses():
    """31b Thm RL2: off-orbit indecomposable values at m = 5, c1 = 1."""
    pytest.importorskip("cypari2")
    out = _run("cubic", "cert_off.py")
    assert "|N_E/Q(z)| = 236  tp: True  indecomposable: True" in out and "|N_E/Q(z)| = 59" in out


def test_sigma6_shape_18_1_7():
    """31c Thm Sigma6: all 81 pairs on (18,1,7) impossible or finite."""
    pytest.importorskip("sympy")
    out = _run("ternary", "genus2.py", "18", "1", "7")
    assert "'c*eps, c square: never': 41" in out and "'degen finite': 40" in out


def test_lemma_tau_residuals():
    """31c Lemma tau (referee check): residual tau-pairs have lambda = Y_ii, gamma-pairs, T_lambda != +-2."""
    pytest.importorskip("sympy")
    out = _run(os.path.join("referee", "ternary"), "aud_tau.py")
    rows = [l for l in out.splitlines() if "Y_ii match" in l]
    assert rows and all("Y_ii match True" in l and "gamma-pair True" in l and "T_lam=+-2? False" in l for l in rows)


def test_theorem_C_symbolic():
    """31d Thm C (referee sympy check): both Aurifeuillian identities."""
    pytest.importorskip("sympy")
    out = _run(os.path.join("referee", "odd"), "symC.py")
    assert "sign 1 0 0" in out and "sign -1 0 0" in out


def test_prop_A_orientation():
    """31d Prop A(ii) (referee, pure Python): [Q_P]^2 = [f_D], never only the inverse."""
    out = _run(os.path.join("referee", "odd"), "indep_propA.py")
    assert "'inv_only': 0" in out and "'neither': 0" in out
