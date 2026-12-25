"""R15 (docs/23_R15.md): unimodular overlattices (limsup S/s = 2), c > 1 frames, rank 4, odd periods, growth."""
import os, sys, json, subprocess, fractions
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R15 = os.path.join(ROOT, "scripts", "r15")


def _run(sub, script, *args, timeout=900):
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R15, sub), capture_output=True,
                          text=True, timeout=timeout).stdout


def _last(out):
    return eval(out.strip().split("\n")[-1], {"Fraction": fractions.Fraction})


@pytest.mark.parametrize("D,mx,m,s", [(4934666301, 3, 4, 6), (14628620731404053, 3, 2, 10), (719648854685, 3, 10, 6)])
def test_overlattice_2s(D, mx, m, s):
    """Thm 23.3: unimodular overlattice of the frame lattice (a = 9, X = [[1,3],[3,8]]) has 2s classes (repo R1 code)."""
    pytest.importorskip("sympy")
    r = _last(_run("coordinator", "ovchk.py", str(D), "9", "1", str(mx), str(m)))
    assert r["s"] == s and r["classical"] and r["Ndet"] == m ** 4 and r["classes"] == 2 * s and r["edges_with_2"] == s
    assert r["squarefree"]


def test_c_gt1_unimodular():
    """Section 2: c > 1 frame lattice at D = 519878 ((b, c) = (1, 6)) is unimodular with S = 2s = 12."""
    pytest.importorskip("sympy")
    r = _last(_run("coordinator", "cchk.py", "519878", "1", "6", "2", "3"))
    assert r["s"] == 6 and r["Ndet"] == 1 and r["classes"] == 12 and r["edges_with_2"] == 6


def test_limsup_certificates():
    """The 28 stored certificates: 2s classes at every even s in 4..34 and at 40."""
    recs = [json.loads(l) for l in open(os.path.join(R15, "limsup", "certs.jsonl")) if l.strip()]
    full = {r["s"] for r in recs if r.get("classes") == 2 * r["s"]}
    assert full >= set(range(4, 36, 2)) | {40}


def test_odd_records():
    """Thm 23.4 data: odd periods with s = 2r + 4 classes on the unit-edge run."""
    recs = [json.loads(l) for l in open(os.path.join(R15, "odd_c", "odd_records.jsonl")) if l.strip()]
    assert recs and all(r["s"] % 2 == 1 and r["classes_R1"] == 2 * r["r"] + 4 == r["indep"] for r in recs)


def test_rank4_overlattice_sum():
    """Thm 23.6(b): rank-4 sum of two unimodular overlattices, S(K,4) = 4s = 24 at s = 6."""
    pytest.importorskip("cypari2")
    r = json.loads(_run("rank", "t_ovsum.py", "30", "29", "1", "1").strip().split("\n")[-1])
    assert r["s"] == 6 and r["rank"] == 4 and r["classes"] == 24 and r["per"] == [4] * 6


@pytest.mark.parametrize("a,pairs,best", [(5, 16, 4), (7, 34, 8)])
def test_thomas_exact_pairs(a, pairs, best):
    """Section 6: exact domino-pair enumeration (self-pairs included); max tau_0 + tau_1 as in R14."""
    pytest.importorskip("numpy"); pytest.importorskip("cypari2")
    out = _run("thomas", "pairs_latx.py", str(a))
    line = next(l for l in out.splitlines() if l.startswith(f"a {a} pairs"))
    assert f"pairs {pairs} " in line and "skipped 0" in line
    assert line.split("(total, cone0, cone1, #vec0, #vec1) (")[1].startswith(f"{best},")
