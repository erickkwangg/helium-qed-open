"""Tests for task H2, run 6: S_R3 at leading order and the assembly of c0, c1 of YPP23 eq:4 (E^(7,0)).

S_R3's symbolic r12 reduction, its angular reduction at random points, the Q9 pipeline check and S_R3,0 at a low node
count against the committed output, a low-node run of the second code path, the assembly's structure (degrees, the
beta_L coefficients) and committed outputs, and the conditional comparison's transcription, fits and committed
output (about 1.5 minutes in total).
"""

import importlib.util
import pathlib
import re
import subprocess
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))
sys.path.insert(0, str(ROOT))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sr3 = _load("s_r3_lo")
cmp70 = _load("c1_70_compare")


def _committed_result(fname, tag_index=3):
    out = {}
    for line in (H2 / fname).read_text().splitlines():
        if line.startswith("  RESULT "):
            p = line.split()
            out[p[1]] = p
    return out


def test_r12_reduction_symbolic():
    d1, d2 = sr3.r12_reduction_check()
    assert d1 == 0 and d2 == 0


@pytest.mark.parametrize("state", ["3S", "3P"])
def test_angular_reduction_random_points(state):
    fns, D = sr3.orbitals(state)
    assert sr3.angular_reduction_check(state, D, fns, np.random.default_rng(1)) < 1e-13


@pytest.mark.parametrize("state", ["3S", "3P"])
def test_route1_q9_norm_and_s_r3(state):
    fns, _ = sr3.orbitals(state)
    I, N = sr3.route1(state, fns, 12, "chi")
    Iq, _ = sr3.route1(state, fns, 12, "psi")
    assert abs(N / sr3.EXACT_NORM[state] - 1) < 1e-13
    q9 = sr3.q9_run5()[state]  # run 5, task H3's quadrature (a different code path)
    assert abs(Iq / N - q9) < 1e-12
    committed = float(_committed_result("s_r3_lo_output.txt")[state][3])
    assert abs(I / N - committed) < 1e-12
    assert committed == pytest.approx({"3S": 0.00860601562535, "3P": 0.01127913991383}[state], abs=1e-13)


def test_route2_low_nodes_close_to_route1():
    from oo_t3_3p import EDGES, integrate
    fns, D = sr3.orbitals("3P")
    Fc, Fn = sr3.route2_integrands("3P", D)
    val = integrate(Fc, 16, EDGES) / integrate(Fn, 16, EDGES)
    committed = float(_committed_result("s_r3_lo_output.txt")["3P"][3])
    assert abs(val - committed) < 2e-7  # converges from below: -9.6e-8 at 16 nodes (committed output)


def test_s_r3_committed_output_checks():
    text = (H2 / "s_r3_lo_output.txt").read_text()
    assert "closed-form r12 integral minus the cancellation-free form: 2^3P 0; 2^3S 0" in text
    devs = [float(x) for x in re.findall(r"minus run 5's value: ([-+0-9.e]+)", text)]
    assert len(devs) == 2 and max(abs(d) for d in devs) < 1e-14
    # route 2 approaches route 1 monotonically, ending within 3e-8
    for st in ("3S", "3P"):
        block = text.split(f"== {st} ==")[1].split("==")[0]
        diffs = [float(x) for x in re.findall(r"minus route 1: ([-+0-9.e]+)", block)]
        assert len(diffs) == 3 and all(d < 0 for d in diffs)
        assert abs(diffs[0]) > abs(diffs[1]) > abs(diffs[2]) and abs(diffs[2]) < 3e-8


def test_assembly_structure():
    asm = _load("c1_70_assembly")
    c0, c1, x0, x1 = asm.expansion()
    S = asm.S
    # beta_L enters as Z^3 beta_L Q1/(2 pi): c0 coefficient Q1_0/(2 pi); c1: (beta_L0 Q1_1 + beta_L1 Q1_0)/(2 pi)
    assert sp.simplify(c0.coeff(x0[S["betaL"]], 1) - x0[S["Q1"]] / (2 * sp.pi)) == 0
    assert sp.simplify(c1.coeff(x1[S["betaL"]], 1) - x0[S["Q1"]] / (2 * sp.pi)) == 0
    assert sp.simplify(c1.coeff(x0[S["betaL"]], 1) - x1[S["Q1"]] / (2 * sp.pi)) == 0
    # E_sec: 2 S_FS, (1/pi)(19/45 - (2/3) ln 2) S_HR, -(7/(3 pi)) S_R3
    assert c1.coeff(x1[S["S_FS"]], 1) == 2
    assert sp.simplify(c1.coeff(x0[S["S_R3"]], 1) + sp.Rational(7, 3) / sp.pi) == 0
    assert sp.simplify(c1.coeff(x1[S["S_HR"]], 1) - (sp.Rational(19, 45) - sp.Rational(2, 3) * sp.log(2)) / sp.pi) == 0
    assert asm.so_annihilates_s_waves()


def test_assembly_committed_output():
    res = _committed_result("c1_70_assembly_output.txt")
    s = {res["3S"][i]: float(res["3S"][i + 1]) for i in range(2, len(res["3S"]), 2)}
    assert s["K0"] == pytest.approx(-1.51942959821908, abs=1e-12)
    assert s["CB0"] == pytest.approx(9 / (8 * np.pi), abs=1e-13)
    assert s["K1"] == pytest.approx(-1.948447417740, abs=1e-10)
    assert s["U1"] < 1e-5
    text = (H2 / "c1_70_assembly_output.txt").read_text()
    assert "beta_L0 implied by c0: -27.381137" in text


def test_compare_transcription_and_fits():
    # the transcription has 11 Z values per state, with the printed uncertainties
    for st in ("3S", "3P"):
        assert sorted(cmp70.BETA_L[st]) == list(range(2, 13))
    assert cmp70.parse_value(r"-26.969\,37\,(2)") == (-26.96937, 2e-5)
    assert cmp70.parse_value(r"-27.381\,138") == (-27.381138, None)
    f = cmp70.fits("3S")
    b1 = np.array([v[0] for v in f.values()])
    assert len(f) == 12 and 1.17 < b1.min() and b1.max() < 1.21
    assert float(np.median(b1)) == pytest.approx(1.190107, abs=1e-6)


def test_compare_committed_output():
    text = (H2 / "c1_70_compare_output.txt").read_text()
    assert text.count("equals the hand transcription: True") == 2
    res = _committed_result("c1_70_compare_output.txt")
    c0, c1, u = float(res["3S"][3]), float(res["3S"][5]), float(res["3S"][7])
    assert abs(c0 - (-11.324577)) < 1e-6  # YPP23 Table 2 c0 (analytic), printed to 1e-6
    assert abs(c1 - 0.3211) <= u + 4e-4  # YPP23 Table 2 c1 = 0.3211(4), conditional on the published beta_L
    out = subprocess.run([sys.executable, str(H2 / "c1_70_compare.py")], capture_output=True, text=True, check=True,
                         cwd=H2).stdout
    for st in ("3S", "3P"):
        line = [ln for ln in out.splitlines() if ln.startswith(f"  RESULT {st}")][0]
        assert line.split() == res[st]


def test_mp_round_off_check_output():
    """s_r3_lo.py --mp: 30-digit route 1 agrees with the float64 RESULT values to the printed 14 decimals."""
    text = (H2 / "s_r3_lo_mp_output.txt").read_text()
    res = _committed_result("s_r3_lo_output.txt")
    for st in ("3S", "3P"):
        rows = re.findall(rf"{st}, (\d+) nodes/panel: S_R3,0 = (\S+)  Q9_0 = (\S+)  norm/exact - 1 = (\S+)", text)
        assert [r[0] for r in rows] == ["16", "24"]
        s16, s24 = float(rows[0][1]), float(rows[1][1])
        assert abs(s16 - s24) < 1e-20 and all(abs(float(r[3])) < 1e-20 for r in rows)
        assert abs(s24 - float(res[st][3])) < 6e-15  # float64 value printed with 14 decimals
        assert abs(float(rows[1][2]) - sr3.q9_run5()[st]) < 1e-13  # Q9 against run 5 (H3's quadrature)


def test_assembly_eq3_selfcheck_in_output():
    text = (H2 / "c1_70_assembly_output.txt").read_text()
    lines = [ln for ln in text.splitlines() if "self-check" in ln]
    assert len(lines) == 2
    for ln, want in zip(lines, ("-0.482877", "-0.288632")):
        assert ln.count(want) == 2


def test_cold_review_comparison_output():
    """The run 6 cold review of S_R3,0: every comparison agrees within the stated error estimates (computed by the
    script), and the script reproduces its committed output."""
    out = subprocess.run([sys.executable, str(H2 / "cold_review_run6" / "compare_with_lead.py")],
                         capture_output=True, text=True, check=True).stdout
    assert out == (H2 / "cold_review_run6" / "compare_with_lead_output.txt").read_text()
    verdicts = re.findall(r"agree: (True|False)", out)
    assert verdicts == ["True"] * 8
    closed = [abs(float(x)) for x in re.findall(r"closed form minus this decimal: (\S+)", out)]
    assert len(closed) == 2 and max(closed) < 1e-28
