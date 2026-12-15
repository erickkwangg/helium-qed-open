"""Tests for N1, run 2: the 3D levels (n1_3d.py) and the n = 2 inner region (n1_inner.py).

The scripts set mpmath precision at import, so recomputations run in subprocesses; nothing in this file
changes the precision of the pytest process."""
import json
import math
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N1 = os.path.join(ROOT, "helium", "derivation", "n1")


def _run(code, timeout=600):
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=timeout, cwd=N1)
    assert r.returncode == 0, r.stderr[-2000:]
    return r.stdout


def test_3d_committed():
    d = json.load(open(os.path.join(N1, "n1_3d.json")))
    A = {c: {k: float(v) for k, v in x.items()} for c, x in d["A_hydrogenic_3d"].items()}
    for k in ("beyond_alpha6", "alpha7_term", "remainder"):
        assert abs(A["T"][k] + A["CT"][k] - A["total"][k]) < 1e-7, k
    assert abs(A["total"]["beyond_alpha6"] - (-0.86602)) < 1e-5            # RV2 (6-point rule) and part 4
    assert abs(A["T"]["beyond_alpha6"] - (-0.7363)) < 1e-4                 # RV1's model, RV2 REPORT 2.3
    assert abs(A["total"]["remainder"] - (-1.9386)) < 1e-4
    assert abs(A["total"]["alpha7_term"] - 1.0726) < 1e-4
    # model orbitals: penetration and polarisation move the 3d value by less than 1%
    B = d["B_model_orbitals"]
    for t in ("M1", "M2", "M3"):
        c = B["corrections_vs_M0"][t]
        assert abs(c["beyond_alpha6"]) < 0.01 * abs(A["total"]["beyond_alpha6"])
    assert 0.0019 < B["corrections_vs_M0"]["M2"]["quantum_defect"] < 0.0023
    # comparison rows: recompute the tensions from the printed inputs
    C = d["C_comparison"]
    shift = float(C["shift_added_to_EI_MHz"])
    assert abs(shift - 0.86602 * 0.13615439946660043) < 1e-5
    u = float(C["shift_uncertainty_MHz"])
    for row in C["rows"]:
        new = float(row["th_minus_exp_published"]) + shift
        sig = math.hypot(float(row["sigma"]), u)
        assert abs(new / sig - float(row["tension_with_shift"])) < 0.01, row
    combined = [r for r in C["rows"] if "combined" in r["route"]][0]
    assert 4.2 < float(combined["tension_with_shift"]) < 4.4


def test_3d_class_split_recomputed():
    """Section A of n1_3d.py, recomputed: the Coulomb-transverse share of the 3d value."""
    out = _run("import n1_3d as m, mpmath as mp\n"
               "print(mp.nstr(m.hyd_avg(lambda s: m.T('CT', s)), 12), mp.nstr(m.hyd_avg(lambda s: m.T('total', s)), 12))")
    ct, tot = (float(x) for x in out.split())
    d = json.load(open(os.path.join(N1, "n1_3d.json")))["A_hydrogenic_3d"]
    assert abs(ct - float(d["CT"]["beyond_alpha6"])) < 1e-8
    assert abs(tot - float(d["total"]["beyond_alpha6"])) < 1e-8
    assert 0.14 < ct / tot < 0.16


def test_3d_model_orbital_quantum_defect():
    """The finite-difference solver on a coarser grid: hydrogenic energy and the M2 quantum defect."""
    out = _run("import n1_3d as m, numpy as np\n"
               "r, u, E0 = m.radial_state(m.V_M0, 2, 0, 0.02, 160.0, -1/18)\n"
               "r, u, E2 = m.radial_state(m.V_M2, 2, 0, 0.02, 160.0, -1/18)\n"
               "print(E0, (3 - 1/np.sqrt(-2*E2)) - (3 - 1/np.sqrt(-2*E0)))")
    E0, dd = (float(x) for x in out.split())
    assert abs(E0 + 1 / 18) < 1e-6
    ref = json.load(open(os.path.join(N1, "n1_3d.json")))["B_model_orbitals"]["corrections_vs_M0"]["M2"]["quantum_defect"]
    assert abs(dd - ref) < 2e-5


def test_inner_committed():
    d = json.load(open(os.path.join(N1, "n1_inner.json")))
    p4 = json.load(open(os.path.join(N1, "n1_averages.json")))
    for name in ("2^3S", "2^3P"):
        a = d[f"A_{name}"]
        tot = float(a["total_omega10"])
        assert abs(tot - float(p4[f"{name}_omega10"]["remainder_beyond_alpha7"])) < 1e-6
        assert abs(sum(float(v) for v in a["regions"].values()) - tot) < 1e-7   # regions stored to 8 digits
        assert abs(float(a["Q3_exact"]) - float(p4[f"{name}_omega10"]["Q3_exact"])) < 1e-9
    assert 59 < d["A_2^3S"]["cumulative_percent_r2_lt_1_2_3_4_5_6_8_10"][3] < 61
    assert 56 < d["A_2^3P"]["cumulative_percent_r2_lt_1_2_3_4_5_6_8_10"][3] < 58
    B = d["B_weights"]
    hyd = {"2^3S": -3.033964, "2^3P": -3.248143}
    for name in ("2^3S", "2^3P"):
        rows = {r["weight"][:3].strip(): r for r in B[name]}
        assert abs(rows["H"]["remainder"] - hyd[name]) < 2e-6
        assert abs(rows["H"]["Q3"] - 4.0) < 1e-5                       # 4 Z^3 <1/r>/2 for He+ 1s x hydrogenic n = 2
    rowsP = {r["weight"][:3].strip(): r for r in B["2^3P"]}
    assert abs(rowsP["HD"]["remainder"] - rowsP["HX"]["remainder"]) < 1e-12      # B(0) = 0 for P states
    for r in d["C_half_power_share"]:
        assert abs(float(r["remainder"]) / float(r["a_c_sqrt_s"]) - float(r["ratio"])) < 1e-4


def test_inner_product_weight_q3_recomputed():
    """Q3 of the Hartree product weights (direct, and antisymmetrised) on a coarser grid."""
    out = _run("import numpy as np, n1_inner as m\n"
               "r, B, B0, E = m.outer_orbital(m.m3.V_M1, 0, 1, -0.15, 0.008, 90.0)\n"
               "A = 4*np.sqrt(2)*np.exp(-2*r); S = np.sum(A*B*r**2)*0.008\n"
               "wd = m.product_weight(B, B0, 0.0, 0.008, r, False); wx = m.product_weight(B, B0, S, 0.008, r, True)\n"
               "print(np.sum(wd/r)*0.008, np.sum(wx/r)*0.008, S)")
    qd, qx, S = (float(x) for x in out.split())
    rows = {r["weight"][:3].strip(): r for r in json.load(open(os.path.join(N1, "n1_inner.json")))["B_weights"]["2^3S"]}
    assert abs(qd - rows["HD"]["Q3"]) < 5e-3
    assert abs(qx - rows["HX"]["Q3"]) < 5e-3
    assert abs(S - json.load(open(os.path.join(N1, "n1_inner.json")))["B_weights"]["2^3S_overlap"]) < 1e-3


def test_halfpower_coefficient():
    """Part 7: a_c from N1's own formula equals RV2's exact value; the response tail tends to 8/3."""
    d = json.load(open(os.path.join(N1, "n1_halfpower.json")))
    assert d["a_c"] == "-848*sqrt(2)*pi**(3/2)/231" and d["a_c_equals_RV2"] is True
    assert abs(float(d["tail"]["1e7"]) - 8 / 3) < 2e-3
    assert abs(float(d["tail_extrapolated"]) - 8 / 3) < 1e-4
    ratios = [float(r) for _, r in d["grid_ratio"]]
    assert all(a > b for a, b in zip(ratios, ratios[1:])) and 0.95 < ratios[0] < 1
    out = _run("import sympy as sp\n"
               "z = sp.Rational(-11, 2)\n"
               "M = sum(c*sp.gamma(z+n)*2**(-(z+n)) for n, c in {0: 3, 1: 6, 2: 5, 3: 2, 4: 1}.items())\n"
               "print(sp.simplify(-sp.Rational(3, 4)*sp.pi*sp.Rational(8, 3)*M + 848*sp.sqrt(2)*sp.pi**sp.Rational(3, 2)/231))")
    assert out.strip() == "0"


def test_n10_values():
    """Part 8: the eight published n = 10 values (RV2 REPORT 2.9) to the last printed digit; 10G recomputed."""
    d = json.load(open(os.path.join(N1, "n1_n10.json")))
    assert len(d["rows"]) == 8
    for r in d["rows"]:
        assert abs(float(r["N1"]) - float(r["published"])) < 0.0005 + 1e-6, r
    out = _run("import n1_n10 as m, mpmath as mp\nprint(mp.nstr(m.level(10, 4)['whole'], 12))")
    assert abs(float(out) - float(d["levels"]["10G"]["whole"])) < 1e-9


def test_corrections_sized():
    """Part 9: the scaling-law sizes, as committed: small at 3d, about 0.6 alpha^7 m in total at n = 2."""
    d = json.load(open(os.path.join(N1, "n1_corrections.json")))
    base3 = float(d["3d_base_beyond_alpha6"])
    for k, v in d["3d"].items():
        lim = 0.03 if k.startswith("multipoles") else 0.005
        assert abs(float(v)) < lim * abs(base3), k
    inner = json.load(open(os.path.join(N1, "n1_inner.json")))["B_weights"]
    for name, lo, hi in (("2^3S", 0.55, 0.7), ("2^3P", 0.5, 0.65)):
        c = d[name]
        tot = sum(abs(float(v)) for k, v in c.items() if not k.startswith("exchange (in the weight"))
        assert lo < tot < hi, (name, tot)
        rows = {r["weight"][:3].strip(): r for r in inner[name]}
        assert abs(float(c["exchange (in the weight, Hartree product)"]) - (rows["HX"]["remainder"] - rows["HD"]["remainder"])) < 1e-5
