"""R13 (docs/21_R13.md): the run lattice and the unboundedness of S(K,2); period-4 family; frame points."""
import os, sys, json, subprocess
import pytest
HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
R13 = os.path.join(ROOT, "scripts", "r13")
DATA = os.path.join(ROOT, "data", "r13")


def _records(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip().startswith("{")]


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R13, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def test_run_lattice_independent():
    """Theorem 21.1 with the coordinator's own arithmetic: positivity, vertex values, indecomposability and
    r + 3 distinct square classes (r = 1, 2, 3, 6; second member for r = 2)."""
    pytest.importorskip("sympy")
    out = [eval(l) for l in _run("runs", "indep_check.py", "1", "2", "3", "6", "2:1").strip().split("\n")]
    assert [o["D"] for o in out[:4]] == [1581, 107429, 81661, 6665505]
    for o in out:
        assert o["pos"] and o["vertices"] and o["indec"] and o["s"] == 2 * o["r"] + 4
        assert o["nvals"] == o["classes"] == o["r"] + 3


def test_run_lattice_records():
    """Section 3: r + 3 classes on 56 fields; S >= s at ten periods; record S >= 88 (data) and one re-run."""
    recs = _records(os.path.join(DATA, "run_211.jsonl"))
    assert len(recs) == 56 and all(r["classes"] >= r["r"] + 3 and r["s"] == 2 * r["r"] + 4 for r in recs)
    big = _records(os.path.join(DATA, "run_big.jsonl"))
    full = sorted(r["s"] for r in big if r["classes"] == r["s"])
    assert set(full) >= {40, 46, 52, 64, 70, 76, 88}
    assert any(r["D"] == 8294787044090984307694187102091365409 and r["classes"] == 88 for r in big)
    r = eval(_run("runs", "runtest2.py", "2", "1", "1", "6", "6", "1", os.devnull).strip().split("\n")[-1])
    assert r["D"] == 6665505 and r["classes"] == 16 == r["s"]


def test_unboundedness_bookkeeping():
    """Lemma 21.2 (referee's code): exactly ceil((r+1)/2) distinct norm forms, h odd iff 3 does not divide r."""
    out = _run("referee", "thmU.py").strip().split("\n")
    rows = [l for l in out if l.startswith("r ")]
    assert len(rows) >= 10
    for l in rows:
        w = l.split()
        r = int(w[1]); hodd = w[w.index("odd") + 1] == "True"
        assert hodd == (r % 3 != 0)
        assert int(w[w.index("forms:") + 1]) == (r + 2) // 2


def test_period4_family_and_m2_family():
    """Theorem 21.5 identities (sympy) and the m_2 = s family D = (2^m+1)(2^m+9) (m = 5, 7, 13)."""
    pytest.importorskip("sympy")
    assert "False" not in _run("runs", "famB_sym.py")
    for l in _run("frames", "famF2.py", "5", "7", "13").strip().split("\n"):
        w = l.split()
        m, s, m2 = int(w[1]), int(w[w.index("s") + 1]), int(w[w.index("m2") + 1])
        assert s == m2 == 2 * m + 2


def test_m2_bound_refuted_data():
    """Section 6: m_2 = 28 at D = 7081 (s = 58) exceeds 2 log2(D) + 2."""
    import math
    recs = [r for r in _records(os.path.join(DATA, "frames_unimodular.jsonl")) if r["D"] == 7081]
    assert recs and max(sum(1 for x in r["best"]["v"] if x == 2) for r in recs) == 28 > 2 * math.log2(7081) + 2
