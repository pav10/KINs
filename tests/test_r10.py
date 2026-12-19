"""R10 (docs/18_R10.md): s = 2 model, Thomas two-facet theorem, class-group model, infinite sporadic
S = kappa = 4 family, sharp non-classical per-edge table.  Fast checks; full runs in docs/07_data.md N."""
import os, sys, json, subprocess
import pytest
HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
R10 = os.path.join(ROOT, "scripts", "r10")
DATA = os.path.join(ROOT, "data")


def _records(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip()]


def _run(sub, script, *args, timeout=600):
    d = os.path.join(R10, sub)
    return subprocess.run([sys.executable, script, *args], cwd=d, capture_output=True, text=True,
                          timeout=timeout).stdout


def test_s2_model_matches_R1():
    """Thms 18.1-18.3: the s = 2 model value equals R1's S for every s = 2 field D <= 100, and
    S = 3 occurs at D = 791 and 9823."""
    m = {r["D"]: r["S_model"] for r in _records(os.path.join(DATA, "r10", "s2_model.jsonl"))}
    r1 = {r["D"]: r["S"] for r in _records(os.path.join(DATA, "complete_S.jsonl")) if r["s"] == 2}
    assert r1 and all(m[D] == S for D, S in r1.items())
    assert m[791] == 3 and m[9823] == 3
    assert all(S <= 4 for S in m.values())


def test_s2_u3_criterion():
    """Thm 18.3(b): u = 3 => S = 4 iff 1+k in {c^2, 5c^2} and 1+2k, k(1+2k) not in Q^2 u D Q^2."""
    from math import isqrt
    sq = lambda n: n > 0 and isqrt(n) ** 2 == n
    for r in _records(os.path.join(DATA, "r10", "s2_model.jsonl")):
        if r["u"] != 3:
            continue
        D, k = r["D"], r["k"]
        good = lambda x: not (sq(x) or (x % D == 0 and sq(x // D)))
        pred = 4 if ((sq(1 + k) or ((1 + k) % 5 == 0 and sq((1 + k) // 5)))
                     and good(1 + 2 * k) and good(k * (1 + 2 * k))) else 2
        assert r["S_model"] == pred, D


def test_thomas_two_facets_symbolic():
    """Thm 18.4: symbolic identities of the two-triangle sail (levels, dets, wall excesses)."""
    pytest.importorskip("sympy")
    out = _run("thomas_facets", "proof_sym.py")
    assert "T2: lambda(rho^2) - 2a*lambda(rho)" in out


def test_thomas_two_facets_data():
    """Thm 18.4 CERTIFIED: sails with order Z[rho] has 2 facets (distances 1, a) and iota = a(a+3), a = 2..80."""
    n = 0
    for line in open(os.path.join(DATA, "r10", "thomas_facets_2_80.txt")):
        if not line.startswith("a "):
            continue
        a = int(line.split()[1])
        assert line.split("(")[1].startswith("2,") and f"'iota', {a * (a + 3)}, {a * (a + 3)}" in line, a
        n += 1
    assert n == 79


def test_thomas_cg_scan():
    """Thm 18.6 (GRH scan): max_c n(c) in {4, 6, 8} for all 127 good a <= 150."""
    sc = _records(os.path.join(DATA, "r10", "thomas_cg_scan.jsonl"))
    vals = {r["a"]: r["max_all"] for r in sc}
    assert len(vals) >= 120 and set(vals.values()) <= {4, 6, 8} and vals[3] == 4 and vals[7] == 8


def test_sporadic_family_symbolic():
    """Thms 18.7-18.8: symbolic proof identities for D_q (s = 10) and E_q (s = 14) families."""
    pytest.importorskip("sympy")
    for s in ("sym.py", "sym2.py"):
        out = _run("sporadic", s)
        assert out and "Traceback" not in out


def test_sporadic_family_certified():
    """Thm 18.7 CERTIFIED: kappa = 4, N(eps) = +1 and 4 classes from the explicit Gram for q <= 30."""
    rs = _records(os.path.join(DATA, "r10", "sporadic_cert60.jsonl"))
    full = [r for r in rs if "kappa" in r]                       # q <= 30: full check; q <= 60: CF shape only
    assert len(full) == 20 and all(r["kappa"] == 4 and r["M_classes"] == 4 and r["Neps"] == 1 for r in full)
    assert all(r["shape"] for r in rs)
    q = {r["q"]: r["D"] for r in rs}
    assert q[2] == 2145 and q[3] == 418285


def test_noncl_q2_twelve_values():
    """Thm 18.10: 12 distinct values on a Q_E = 2 edge at D = 187 (exact rebuild)."""
    out = _run("noncl", "cert187.py", "187", "1", "3,1,1", "-4,-1,0", "1")
    assert "Q 2 rootpairs 12 distinct values 12" in out
