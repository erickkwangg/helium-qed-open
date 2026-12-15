"""Tests for N1, run 1: the derived two-photon-exchange kernel (helium/derivation/n1/).

The scripts set mpmath precision at import, so they run in subprocesses here; nothing in this file
changes the precision of the pytest process."""
import json
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N1 = os.path.join(ROOT, "helium", "derivation", "n1")


def test_derivation_reruns_and_checks_pass(tmp_path):
    """Part 1 (exact): run a copy in a temporary directory; every assert in it must pass, and its
    output must equal the committed output."""
    shutil.copy(os.path.join(N1, "n1_kernel_derivation.py"), tmp_path)
    r = subprocess.run([sys.executable, "-I", str(tmp_path / "n1_kernel_derivation.py")],
                       capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]
    new = (tmp_path / "n1_kernel_derivation_output.txt").read_text()
    old = open(os.path.join(N1, "n1_kernel_derivation_output.txt")).read()
    assert new == old
    for line in ("T : 3 orderings", "CT: 6 orderings; sum = d^2 X * (-2/(K + w))",
                 "T + SS = -K*Kp*f/((K + Kp)*(K + w)*(Kp + w))",
                 "ratio (mine / printed) after gammasimp = 1",
                 "c = -193/165 + EulerGamma + log(2)",
                 "far zone, total: U -> (11/4) alpha(0)/s^4"):
        assert line in new, line


def test_committed_limits():
    """The three limits N1 asks for, and the class split, as committed (exact strings)."""
    d = json.load(open(os.path.join(N1, "n1_kernel_derivation.json")))
    lim = d["limits_exact"]
    assert lim["total"] == ["88/45", "-193/165 + EulerGamma + log(2)"]
    assert lim["T+SS"] == ["16/9", "-17/15 + EulerGamma + 11*log(2)/10"]
    assert lim["CT"] == ["8/45", "-23/15 + EulerGamma"]
    assert lim["total_pow"] == ["pi", "-7/6", "pi/3"]
    assert lim["total_far"] == "-11/4" and lim["T+SS_far"] == "5/4" and lim["CT_far"] == "-4"
    assert d["kernel_total_R6"] == "2*exp(-2*u)*(u**4 + 2*u**3 + 5*u**2 + 6*u + 3) - 6"


def test_committed_numbers_against_rv2_and_n3():
    d = json.load(open(os.path.join(N1, "n1_kernel_numerics.json")))
    assert float(d["worst_rel_diff_vs_RV2"]) < 2e-6
    assert float(d["worst_rel_diff_vs_N3"]) < 1e-10
    row = d["T_table"]["0.0823"]
    assert abs(float(row["T_total"]) + 5.9499447614) < 1e-9
    assert abs(float(row["T_RV1_mechanism"]) + 5.13480568382) < 1e-9
    for key, r in d["T_table"].items():
        assert abs(float(r["T_total"]) - float(r["T_RV1_mechanism"]) - float(r["T_CT"])) < 1e-12
        assert float(r["T_CT"]) < 0                      # same sign as RV1's mechanism at every s


def test_one_point_recomputed():
    """Part 2: recompute T at s = 0.3 (total and RV1's mechanism) in a subprocess."""
    code = (
        "import sys, json; sys.path.insert(0, %r); import mpmath as mp; import n1_kernel_numerics as m;"
        "m.S_M4 = mp.mpf(319)/12; s = mp.mpf('0.3');"
        "Ut = m.U_sub('total', s) + mp.pi/s**3; UT = m.U_sub('TT', s);"
        "Tt = 3*mp.pi/4*(Ut - mp.pi/s**3 + mp.mpf(7)/6/s**2 - mp.pi/3/s);"
        "TT = 3*mp.pi/4*(UT + 1/(2*s**2) - mp.pi/4/s);"
        "print(json.dumps([mp.nstr(Tt, 20), mp.nstr(TT, 20)]))" % N1
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=600, cwd=N1)
    assert r.returncode == 0, r.stderr[-2000:]
    Tt, TT = (float(x) for x in json.loads(r.stdout.strip().splitlines()[-1]))
    d = json.load(open(os.path.join(N1, "n1_kernel_numerics.json")))["T_table"]["0.3"]
    assert abs(Tt - float(d["T_total"])) < 1e-12
    assert abs(TT - float(d["T_RV1_mechanism"])) < 1e-12
    assert abs(TT + 2.6638074578439306) < 1e-12        # N3's blind value (results.json)
