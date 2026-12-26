"""R14 (docs/22_R14.md): frame lattices of a run, limsup S/s >= 1, S(K,2) = 2s certificates."""
import os, sys, json, subprocess
import pytest
HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
R14 = os.path.join(ROOT, "scripts", "r14")
DATA = os.path.join(ROOT, "data", "r14")


def _records(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip().startswith("{")]


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R14, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


@pytest.mark.parametrize("D,a,i,m,s", [(6336057, 9, 1, 3, 6), (197399876226, 12, 5, 6, 8),
                                       (622678603428806470, 8, 3, 4, 12)])
def test_S_equals_2s(D, a, i, m, s):
    """Section 5: unimodular interior frame lattice has 2s classes, two values on every edge (repo R1 code)."""
    pytest.importorskip("sympy")
    r = eval(_run("frames", "coordinator_check.py", str(D), str(a), str(i), str(m)).strip().split("\n")[-1],
             {"Fraction": __import__("fractions").Fraction})
    assert r["s"] == s and r["squarefree"] and r["det_totpos"] and r["Ndet"] == 1
    assert r["classes"] == 2 * s and r["edges_with_2"] == s


def test_certificate_data():
    """All stored unimodular records with classes = 2s; the periods listed in docs/22_R14.md section 5."""
    recs = _records(os.path.join(DATA, "unimodular_s2.jsonl")) + _records(os.path.join(DATA, "unimodular_s3.jsonl"))
    full = {r["s"] for r in recs if r["classes"] == 2 * r["s"]}
    assert full >= {6, 8, 12, 14, 18, 20, 22, 28, 30, 32, 36, 42, 46, 52, 54, 58}
    assert any(r["s"] == 58 and r["classes"] == 116 for r in recs)


def test_thm5_consistency():
    """Theorem 22.5 data: generic members give exactly s classes (a = 9)."""
    recs = _records(os.path.join(DATA, "thm5_check.jsonl"))
    assert len(recs) >= 20 and all(r["classes"] == r["s"] for r in recs)


@pytest.mark.parametrize("a,best", [(5, 4), (7, 8)])
def test_thomas_domino_pairs(a, best):
    """Section 6: maximum of tau_0 + tau_1 over lattices containing a domino pair (complete N_2 is 6 and 8)."""
    pytest.importorskip("numpy")
    out = _run("thomas", "pairs_lat.py", str(a))
    line = next(l for l in out.splitlines() if l.startswith(f"a {a} pairs"))
    assert "skipped 0" in line and line.split("(total, cone0, cone1, #vec0, #vec1) (")[1].startswith(f"{best},")
