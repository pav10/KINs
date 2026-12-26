"""R17 (docs/25_R17.md): cubic N_2 unbounded (twisted run lattice), rank-3 s = 2 family, odd-shape G2, split planes,
Thomas triangle certificate."""
import os, sys, json, subprocess
import pytest
ROOT = os.path.join(os.path.dirname(__file__), "..")
R17 = os.path.join(ROOT, "scripts", "r17")


def _run(sub, script, *args, timeout=900, env=None):
    e = dict(os.environ, **(env or {}))
    return subprocess.run([sys.executable, script, *args], cwd=os.path.join(R17, sub), capture_output=True,
                          text=True, timeout=timeout, env=e).stdout


def test_cubic_twisted_m29():
    """Thm A/B (25d): twisted run lattice at m = 29 has 27 indecomposable values in distinct classes (referee's
    complete enumeration, no GRH)."""
    pytest.importorskip("cypari2")
    pytest.importorskip("mpmath")
    out = _run(os.path.join("referee", "cubic"), "aud17.py", "29")
    assert ": 27 values" in out and "pairs with square norm product: []" in out


def test_cubic_cert_m29():
    """Author's certifier at m = 29: (M) holds, proved run [-12, 12], 25 classes."""
    pytest.importorskip("cypari2")
    out = _run("cubic", "records.py", "29")
    assert "(M)=True" in out and "classes=25" in out and "sqnormpairs=0" in out


def test_ternary_s2_family():
    """Thm B (25c): N_v = (O^3, I + mu v v^T), v = (1,2,3), at D = 1230 (s = 2) represents 6 classes = 2s + 2."""
    out = _run("ternary", "fam_gen.py", "35", "5", "1", "2", "3")
    d = json.loads(out.strip().splitlines()[-1])
    assert d["D"] == 1230 and d["classes"] == 6


def test_ternary_d38():
    """D = 38: unimodular ternary overlattice of index 43 with 6 classes, so S(Q(sqrt 38), 3) = 6."""
    out = _run("ternary", "cert_s2.py", "38", "1", "0", "1", "3", "1", "4")
    d = json.loads(out)
    assert d["NdetF"] == 43 ** 2
    ov = d["overlattices"][0]
    assert ov["classes"] == 6 or (isinstance(ov["classes"], list) and len(ov["classes"]) == 6)


def test_odd_G2():
    """Thm C/D (25b): G2((10,4,4,10)) = 3, attained by X = (3,4,8) on E_0."""
    out = _run("odd", "gen.py", "[10,4,4,10]")
    assert "best left count (3, 0, (3, 4, 8))" in out


def test_split_planes_two_values():
    """Referee theorem (25a): split frame planes carry <= 2 value orbits (edge model, D <= 60)."""
    out = _run(os.path.join("referee", "planes"), "splitframe.py", "2", "60", "2")
    hist = eval(out.split("hist (orbits, classes)")[1].splitlines()[0])
    assert hist and max(k[0] for k in hist) <= 2


def test_genus_injectivity():
    """Lemma G1 (25a): beta -> (u, N beta) injective on indecomposable orbits, p < 2000."""
    out = _run("planes", "tinj.py", "2000")
    assert "collisions 0" in out


@pytest.mark.parametrize("a", [47, 48])
def test_thomas_triangles_new_a(a):
    """S1 certificate (25e): no (2,2,2) configuration at a = 47, 48 (new exact pair data)."""
    out = _run("thomas", "tri2.py", str(a), env={"PXDIR": os.path.join(R17, "thomas", "px") + os.sep})
    assert ("a %d triangles 0" % a) in out
