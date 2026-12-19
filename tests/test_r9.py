"""R9 (docs/17_R9.md): matrix model for s = 1, S = kappa classification, non-classical per-edge bound,
sign rule.  Fast checks only; the full certified runs are listed in docs/07_data.md section M."""
import os, sys, json, subprocess
import pytest
HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
R9 = os.path.join(ROOT, "scripts", "r9")
DATA = os.path.join(ROOT, "data")


def _records(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip()]


def test_s1_exact_matches_R1():
    """Theorems M1-M3: the quaternion/triple evaluation of S for s = 1 fields equals R1 for D <= 100."""
    s1 = {r["D"]: r["S"] for r in _records(os.path.join(DATA, "r9", "s1_exact.jsonl"))}
    r1 = {r["D"]: r["S"] for r in _records(os.path.join(DATA, "complete_S.jsonl"))}
    common = [D for D in s1 if D in r1]
    assert len(common) >= 8
    for D in common:
        assert s1[D] == r1[D], D
    assert s1[82] == 4 and s1[26] == 2 and s1[85] == 3


def test_s1_fast_reruns():
    """Re-run the s = 1 evaluation for m <= 12 and compare with the stored certified values."""
    out = subprocess.run([sys.executable, os.path.join(R9, "matrix", "fast.py"), "1", "12"],
                         capture_output=True, text=True, timeout=300).stdout
    new = {r["D"]: r["S"] for r in map(json.loads, out.split("\n")[:-1]) if r}
    old = {r["D"]: r["S"] for r in _records(os.path.join(DATA, "r9", "s1_exact.jsonl"))}
    assert new and all(old[D] == S for D, S in new.items())


def test_kappa_classification_D_le_5000():
    """Section 3: S = kappa exactly at D in {2} u {n^2-1, n even} u {n^2-4, n odd} u {33, 2145} for D <= 5000."""
    from math import isqrt
    def fam(D):
        for c in (1, 4):
            n = isqrt(D + c)
            if n * n == D + c and n % 2 == (0 if c == 1 else 1):
                return True
        return False
    eq = {r["D"] for r in _records(os.path.join(DATA, "r9", "kappa_5000.jsonl")) if r["eq"]}
    eq |= {r["D"] for r in _records(os.path.join(DATA, "complete_S.jsonl")) if r["S"] == r["kappa"]}
    extra = sorted(D for D in eq if not fam(D) and D not in (2, 5))
    assert extra == [33, 2145], extra


def test_kappa_witness_33():
    sys.path.insert(0, os.path.join(R9, "kappa"))
    import kappa_test
    r = kappa_test.kappa_test(33)
    assert r["eq"] and r["kappa"] == 4


def test_noncl_generic_edges():
    """Theorem N2: an explicit A2 lattice puts 3 values on every long generic edge (D < 100)."""
    out = subprocess.run([sys.executable, os.path.join(R9, "noncl", "a2_check.py"), "100"],
                         capture_output=True, text=True, timeout=300).stdout.strip().split("\n")[-1]
    tested, ok = [int(w) for w in out.replace("edges tested", "").replace("ok", "").split()]
    assert tested == ok and tested > 50


def test_sign_rule():
    """G.1 / G.3 (scripts/r8/sign_check.py)."""
    out = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "r8", "sign_check.py")],
                         capture_output=True, text=True, timeout=300).stdout
    assert "sign-rule failures 0" in out and "odd-ramified-principal 0" in out
