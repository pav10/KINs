"""R12 (docs/20_R12.md): exact S at s = 3, 4 (S = 2s + 2 = 8 at s = 3), two-value-edge identities,
Thomas structure (N_2 <= 12), sporadic scheme settled, non-classical duality / s = 2."""
import os, sys, json, subprocess, collections
import pytest
HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
R12 = os.path.join(ROOT, "scripts", "r12")
DATA = os.path.join(ROOT, "data", "r12")


def _records(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip().startswith("{")]


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R12, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_s3_S_equals_2s_plus_2():
    """Theorem 20.2: S = 8 at s = 3 exactly at D = 24701, 35113, 44581, 58145 among D < 60000; one re-run."""
    recs = _records(os.path.join(DATA, "s3_unimodular.jsonl"))
    assert len(recs) == 221 and all(r["s"] == 3 for r in recs)
    assert sorted(r["D"] for r in recs if r["Suni"] == 8) == [24701, 35113, 44581, 58145]
    assert max(r["Suni"] for r in recs) == 8
    out = _run("s34", "unimod.py", os.devnull, "24701")
    assert "Suni 8" in out


def test_s4_exact_table():
    """Theorem 20.3: exact S for the 756 fields with s = 4, 101 <= D <= 30000."""
    recs = _records(os.path.join(DATA, "s4_exact.jsonl"))
    assert len(recs) == 756
    assert collections.Counter(r["S"] for r in recs) == {2: 577, 3: 33, 4: 114, 6: 26, 8: 6}
    assert all(r["S"] == max(2, r["S2"], r["S1"]) for r in recs)
    assert all(r["S"] == 2 for r in recs if r["u"] == 1)          # Theorem 20.4
    out = _run("s34", "s1model.py", os.devnull, "141")
    assert "S1* 4" in out


def test_sporadic_scheme_settled():
    """Theorems 20.17-20.19: criterion instances, the S = 3 lattice, and the Gram test on known fields."""
    assert "failures: 0" in _run("sporadic", "check_ineq.py").strip().split("\n")[-1]
    assert all("classes 3" in l for l in _run("sporadic", "s3.py").strip().split("\n")[-2:])
    out = [eval(l) for l in _run("sporadic", "gramtest.py", "33", "2145", "141").strip().split("\n")]
    assert out[0]["eq"] and out[1]["eq"] and out[0]["kappa"] == out[1]["kappa"] == 4
    hits = [r for r in _records(os.path.join(DATA, "sporadic_scan34.jsonl")) if "D" in r]
    assert [r["D"] for r in hits] == [418285]


def test_thomas_symbolic_facts():
    """F1-F5 of docs/20a_thomas_proofs.txt (sympy) and the cube structure of the a = 43 certificate."""
    pytest.importorskip("sympy")
    out = _run("thomas", "sym1.py")
    assert out.count("OK") >= 5 and "FAIL" not in out
    out = _run("thomas", "an.py", os.path.join(ROOT, "data", "r11", "cert43.json"))
    assert "cone1" in out


def test_noncl_s2():
    """Section 5: exact S_nc at s = 2 (D = 38: 12) and S_nc = 12 at k = 3 (D = 903); scan table."""
    pytest.importorskip("cypari2")
    r = json.loads(_run("noncl", "s2nc.py", "38").strip().split("\n")[-1])
    assert r["S_nc"] == 12
    r = json.loads(_run("noncl", "k3.py", "20", "20").strip().split("\n")[-1])
    assert r["D"] == 903 and r["classes"] == 12
    recs = {r["D"]: r["S_nc"] for r in _records(os.path.join(DATA, "noncl_s2.jsonl"))}
    assert len(recs) == 82 and all(recs[D] == 6 for D in (230, 582, 1095, 1239, 1245))


@pytest.mark.slow
def test_two_value_edge_identities():
    """Theorems 20.7, 20.8, Lemma 20.11 on all model lattices, D <= 60."""
    pytest.importorskip("mpmath")
    out = _run("visibility", "verify12.py", "2", "60", timeout=3000).strip().split("\n")[-1]
    assert "(0 bad)" in out
