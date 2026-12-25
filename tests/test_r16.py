"""R16 (docs/24_R16.md): ternary upper bound, odd-period obstructions, planes, Thomas rest pairs, cubic run lattices."""
import os, sys, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R16 = os.path.join(ROOT, "scripts", "r16")


def _run(sub, script, *args, timeout=900):
    p = subprocess.run([sys.executable, script, *args], cwd=os.path.join(R16, sub), capture_output=True,
                       text=True, timeout=timeout)
    return p.stdout


def test_odd_pell_structure():
    """Thm 2.2 (24b): F(t) is linear only for j = 0, det X = 0; otherwise lc > 0, disc != 0 (referee script)."""
    pytest.importorskip("sympy")
    out = _run(os.path.join("referee", "odd"), "thm22.py", "3", "4")
    line = [l for l in out.splitlines() if l.startswith("frames")][0].split()
    assert int(line[1]) > 1000 and line[-1] == "0"
    assert "edges where #X at k=1000 exceeds k=40: 0" in out


def test_odd_cm_structure():
    """Thm 1 (24b): det of unimodular lattices lies in d1*K^2 and is not a square (R12-type fields)."""
    out = _run("odd", "cmchk.py", timeout=900)
    rows = [l for l in out.splitlines() if "det in d1*K^2" in l]
    assert rows and all("det in d1*K^2: True" in l and "det not a square: True" in l for l in rows)


def test_plane_chain_run():
    """Thm 7 (24c): an R13 run lattice (D = 81661) has its 6 values in one plane, in sail order, within the bound."""
    out = _run(os.path.join("referee", "planes"), "t_runs.py", "81661")
    rows = [l for l in out.splitlines() if l.startswith("edge")]
    assert rows and all("max classes/plane 6" in l and "viol []" in l and "order ok True" in l for l in rows)


@pytest.mark.parametrize("a,mx", [(7, 8), (34, 10)])
def test_thomas_rest_pairs(a, mx):
    """Lemma B (24d): overlattices of the rest pairs alone reproduce the R15 maxima at a = 7 and 34."""
    out = _run("thomas", "restlat.py", str(a))
    head = out.splitlines()[0].split()
    assert head[head.index("skipped") + 1] == "0"
    assert out.splitlines()[0].split("max (")[1].startswith("%d," % mx)


@pytest.mark.parametrize("n,run", [(23, 5), (10003, 11)])
def test_cubic_run(n, run):
    """Thm 6 (24e): the cubic run lattice at n represents `run` indecomposables in distinct square classes
    (exact interval enumeration, no PARI in the logic)."""
    pytest.importorskip("mpmath")
    out = _run(os.path.join("referee", "cubic"), "aud.py", str(n), "7")
    last = [l for l in out.splitlines() if l.startswith("run")][-1]
    assert ("len %d " % run) in last and last.endswith("[]")


def test_cubic_MN_unconditional():
    """(M) R_F = O_K and (N) beta >> 0 at n = 23, certified without GRH (referee mn.py)."""
    pytest.importorskip("cypari2")
    out = _run(os.path.join("referee", "cubic"), "mn.py", "23")
    assert "(M) True" in out and "beta >> 0 : True" in out
