"""W3 run 30 (step 6, exploratory): tests of helium/w3/el2_p_split.py, the two-electron (K) part of E_L2 of 2^3P
apart. No number here is tested against a published one (none exists for the K part); the stored rows are tested
against the state's own direct values and against the stored row of el2_p_pl2.py on the same basis."""
import json
import math
import pathlib
import sys

import mpmath as mp
import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_p_pl2 as ep  # noqa: E402
import el2_p_split as ps  # noqa: E402


def made_up_row(seed=5, n=30, omega_s=10):
    """Three families with made-up poles; the first has one negative omega, as the 3S^e family of 2^3P has."""
    rng = np.random.default_rng(seed)
    fams = {}
    for fam in ("S", "Pe", "D"):
        om = np.sort(10 ** rng.uniform(-1.0, 6, n))
        if fam == "S":
            om[0] = -0.042
        fams[fam] = {"omegas": list(om), "alpha_K": list(rng.normal(size=n) / (1 + np.abs(om))),
                     "beta": list(rng.normal(size=n) / (1 + np.abs(om)) ** 0.5), "N": n,
                     "check1_b_quadrature_error": 1e-12, "check2_J_quadrature_b_relative": 1e-12,
                     "check3_J_spectrum_minus_solve_relative": [1e-12, -1e-12, 1e-12]}
    return {"families": fams, "s": 0.41, "omega_s": omega_s, "omega": 4, "rungs": ep.LADDER}


def test_pure_sum_is_the_finite_part_of_the_principal_value():
    """E_K = (4/3 pi) lim [PV int_0^K k P_K dk - A_K,N K - D_K,N ln K] with the principal value in closed form per
    pseudostate (K - omega ln|1 + K/omega|, either sign of omega), against k_sums' pure sum; 60 digits, K = 1e40."""
    row = made_up_row()
    s = ps.k_sums(row)
    assert s["negative"] == 1
    mp.mp.dps = 60
    K = mp.mpf(10) ** 40
    tot, A, D = mp.mpf(0), mp.mpf(0), mp.mpf(0)
    for fam, part in row["families"].items():
        c = ep.CONTRACTION[fam] * 3 * mp.mpf(row["s"])
        for om, ak, be in zip(part["omegas"], part["alpha_K"], part["beta"]):
            t, om = mp.mpf(ak) * mp.mpf(be) / c, mp.mpf(om)
            tot += -t * (K - om * mp.log(abs(1 + K / om)))
            A += -t
            D += t * om
    fp = ps.C2 * (tot - A * K - D * mp.log(K))
    assert abs(float(fp) - s["pure"]) < 1e-12 * max(1.0, abs(s["pure"]))
    assert abs(float(A) - s["A_K_N"]) < 1e-13 and abs(float(D) - s["D_K_N"]) < 1e-11 * abs(s["D_K_N"])
    mp.mp.dps = 15


def test_pv_kernel_at_a_negative_omega():
    """el2_p_pl2.pv_kernel, which the closed form rests on, against a numerical principal value (mpmath)."""
    om, K = -0.042, 7.0
    mp.mp.dps = 30
    eps = mp.mpf(10) ** -12
    k0 = -mp.mpf(om)
    num = (mp.quad(lambda k: k / (om + k), [0, k0 / 2, k0 - eps]) + mp.quad(lambda k: k / (om + k), [k0 + eps, 2 * k0, K]))
    assert abs(float(num) - float(ep.pv_kernel(np.array([om]), K)[0])) < 1e-9
    mp.mp.dps = 15


def test_kp_k_tends_to_the_sums():
    """k P_K,N -> A_K,N + D_K,N/k for k far above every pole."""
    row = made_up_row()
    s = ps.k_sums(row)
    k = 1e12
    assert abs(k * (ps.kp_k(row, k)[0] - s["A_K_N"]) - s["D_K_N"]) < 1e-3 * abs(s["D_K_N"]) + 1e-3


def test_above_adds_up():
    row = made_up_row()
    s = ps.k_sums(row)
    om, t = ps.k_terms(row)
    neg = float(-ps.C2 * np.sum(t[om < 0] * om[om < 0] * np.log(np.abs(om[om < 0]))))
    assert abs(ps.above(row, 1e-300) + neg - s["pure"]) < 1e-12
    assert abs(ps.above(row, 40.0) + ps.above(row, 1e-300) - ps.above(row, 1e-300)
               - float(-ps.C2 * np.sum(t[om >= 40] * om[om >= 40] * np.log(om[om >= 40])))) < 1e-12
    fam_sum = sum(ps.k_sums(row, f)["pure"] for f in row["families"])
    assert abs(fam_sum - s["pure"]) < 1e-12


def test_shifted_ladder():
    """The rung at 5 kept; from 15/2 on the standard ladder's rungs times 3/2 (half a step of a ladder of ratio 2,
    in the half-step ladder's sense: R3c's midpoints 15 * 2^j)."""
    from fractions import Fraction
    assert ps.SHIFTED[0] == "5" == ep.LADDER[0] and len(ps.SHIFTED) == len(ep.LADDER) + 1
    assert [Fraction(x) for x in ps.SHIFTED[1:]] == [Fraction(x) * Fraction(3, 2) for x in ep.LADDER]


def _direct(d_k2=-6.0, a_k=0.8):
    return [{"omega": o, "order": n, "norm_rel": 1e-10, "A_K": a_k, "D_K2": d_k2, "Q3": 4.0} for o, n in
            ((8, 10), (10, 10), (10, 12))]


def test_rule_on_made_up_rows():
    """The estimator is -(4/3 pi) D_K2(direct) times the row's ratio; equal rows give u = (d) + (e) only; a failed
    guard or a missing row gives no value."""
    row = made_up_row()
    s = ps.k_sums(row)
    rows = {k: dict(row, omega_s=10 if k == "W10" else 8) for k in ps.NAMES}
    res = ps.apply_rule(rows, _direct(d_k2=s["D_K_N"], a_k=s["A_K_N"]))
    assert res["value"] is not None and abs(res["value"] - (-ps.C2 * s["D_K_N"] * s["ratio"])) < 1e-12
    assert abs(res["value"] - s["pure"]) < 1e-10          # the direct strength is the row's own here
    u = res["u_terms"]
    assert u["a_state"] == u["b_families"] == u["c_rungs"] == 0 and u["f_quadrature"] == 0
    assert abs(res["u"] - sum(u.values())) < 1e-15
    bad = ps.apply_rule(rows, _direct(d_k2=1.05 * s["D_K_N"], a_k=s["A_K_N"]))      # 5 % off: guard DK
    assert bad["value"] is None and any("DK" in w for w in bad["why"])
    assert ps.apply_rule({k: v for k, v in rows.items() if k != "X8"}, _direct())["value"] is None
    worse = _direct(d_k2=s["D_K_N"], a_k=s["A_K_N"])
    worse[1]["norm_rel"] = 1e-6
    assert ps.apply_rule(rows, worse)["value"] is None


# ---------------------------------------------------------------------------------------------------------------
# the stored rows and the stored outcome

def _stored():
    rows = {k: json.loads((ps.ROWS / f"{v}.json").read_text()) for k, v in ps.NAMES.items()}
    direct = json.loads((W3 / "el2_p_split_direct.json").read_text())["rows"]
    return rows, direct


def test_rebuilt_row_is_the_stored_row_of_el2_p_pl2():
    """W10 has the basis of el2_p_pl2_rows/S10_O4.json (run 14): the wrappers change nothing but add alpha_K."""
    rows, _ = _stored()
    new, old = rows["W10"], json.loads((W3 / "el2_p_pl2_rows" / "S10_O4.json").read_text())
    assert [p["N"] for p in new["families"].values()] == [p["N"] for p in old["families"].values()]
    assert abs(new["closure_ab"] / old["closure_ab"] - 1) < 1e-9
    assert abs(new["trk"] - old["trk"]) < 1e-6 and abs(new["sum_w"] / old["sum_w"] - 1) < 1e-9
    for fam in new["families"]:
        a, b = new["families"][fam], old["families"][fam]
        # two builds of a double-precision spectrum whose largest eigenvalue is 1e8: the lowest omega of the 3S^e
        # family differs by 1.3e-9 between them (check 3's limit is 1e-7); my first limit here, 1e-9, was too tight
        assert abs(a["lowest_omega"] - b["lowest_omega"]) < 1e-7
        assert len(a["alpha_K"]) == a["N"] == len(a["omegas"])


def test_direct_A_K_is_half_of_rule_A2P_K():
    """A_K of `direct_row` against K/2 of el2_p_a2.row_p's stored rows (rule A2P, run 12), same state and order."""
    _, direct = _stored()
    a2 = {(r["omega"], r["order"]): r for r in json.loads((W3 / "el2_a2_g3_23P.json").read_text())["rows"]}
    seen = 0
    for r in direct:
        key = (r["omega"], r["order"])
        if key in a2:
            assert abs(r["A_K"] - 0.5 * a2[key]["K"]) < 1e-11
            seen += 1
    assert seen >= 2


def test_stored_rows_pass_the_guards_and_give_the_stored_outcome():
    rows, direct = _stored()
    res = ps.apply_rule(rows, direct)
    assert res["why"] == [] and res["value"] is not None
    for key, g in res["guards"].items():
        for name, v in g.items():
            assert v <= ps.LIMITS[name], (key, name, v)
    stored = json.loads((W3 / "el2_p_split_23P.json").read_text())["rule"]
    assert abs(stored["value"] - res["value"]) < 1e-12 and abs(stored["u"] - res["u"]) < 1e-12
    # the one negative omega is the 2^3S state below 2^3P, in the 3S^e family only
    for row in rows.values():
        assert [ps.k_sums(row, f)["negative"] for f in ("S", "Pe", "D")] == [1, 0, 0]


@pytest.mark.slow
def test_direct_row_on_a_small_state_equals_row_p():
    """The fields of `direct_row` are those of el2_p_a2.row_p: A_K = K/2 at Omega = 4, order 6 (20 s)."""
    import el2_p_a2
    from states import solve_state
    st = solve_state("2^3P", 4)
    a, b = ps.direct_row(st, 6), el2_p_a2.row_p(st, 6)
    assert abs(a["A_K"] - 0.5 * b["K"]) < 1e-13 and abs(a["norm_rel"] - b["norm_rel"]) < 1e-13
    assert a["D_K2"] < 0


# ---------------------------------------------------------------------------------------------------------------
# el_cross_strengths.py: the cross strengths in Table 4's operators (N2's P-042, P-043) beside the quadrature

def _strengths():
    import el_cross_strengths as cs
    return cs


def test_cross_strength_formulas_are_those_of_N2s_stored_outputs():
    """The coefficients typed in el_cross_strengths.combos against the lines N2's scripts wrote (exact SymPy there)."""
    import re
    import sympy as sp
    cs = _strengths()
    Q3, Q10, Q18, Q62, Zs = sp.symbols("Q3 Q10 Q18 Q62 Z")
    n2 = ROOT / "helium" / "derivation" / "n2"
    line = next(x for x in (n2 / "n2_cross_logs_output.txt").read_text().splitlines() if "D_2b,cross (RBL22 normalisation" in x)
    rbl = sp.sympify(line.split("=")[1], locals={"Q3": Q3, "Q10": Q10, "Q62": Q62, "Z": Zs})
    unit = {"Q3": (1.0, 0.0), "Q10": (0.0, 0.0), "Q18": (0.0, 0.0), "Q62": (0.0, 0.0)}
    for name, sym in (("Q3", Q3), ("Q10", Q10), ("Q62", Q62)):
        q = dict(unit, Q3=(0.0, 0.0))
        q[name] = (1.0, 0.0)
        mine = cs.combos(q)["D_K_cross"][0]                       # YPP18's normalisation: half of RBL22's
        assert abs(2 * mine - float(rbl.diff(sym).subs(Zs, cs.Z))) < 1e-14, name
    line = next(x for x in (n2 / "n2_l3_cross_output.txt").read_text().splitlines() if x.strip().startswith("D_3,cross ="))
    got = {m.group(2): sp.Rational(m.group(1).replace(" ", "")) for m in
           re.finditer(r"([+-]?\s*\d+/\d+) Z (Q\d+)", line.split("=")[1].split("(")[0])}
    assert got == {"Q3": sp.Rational(-2, 15), "Q62": sp.Rational(4, 5), "Q18": sp.Rational(7, 5)}
    for name, coeff in got.items():
        q = {k: (0.0, 0.0) for k in unit}
        q[name] = (1.0, 0.0)
        assert abs(cs.combos(q)["D_3_cross_Z"][0] - float(coeff) * cs.Z) < 1e-14, name


def test_model_shares_ten_and_one_eleventh():
    """c_2 (-2Z/3) Q3 and c_3 (-2Z/15) Q3 are 10/11 and 1/11 of RV5's -(44/(45 pi)) Z Q3."""
    cs = _strengths()
    c = cs.combos({"Q3": (1.0, 0.0), "Q10": (0.0, 0.0), "Q18": (0.0, 0.0), "Q62": (0.0, 0.0)})
    assert abs(cs.C2 * c["D_K_cross"][0] / c["model_cross"][0] - 10 / 11) < 1e-14
    assert abs(cs.C3 * c["D_3_cross_Z"][0] / c["model_cross"][0] - 1 / 11) < 1e-14
    assert abs(c["model_K"][0] + c["model_L3"][0] - c["model_cross"][0]) < 1e-15


def test_strengths_by_quadrature_equal_the_operator_forms():
    """Two code paths that share only the state: run 29's quadrature of the label strengths of 2^3S (and this run's
    D_K2 of 2^3P) against N2's operator forms with H3's Table 4 values. The states of the quadrature are at
    Omega = 10, H3's at larger Omega: the limits are the states' own steps (2^3S 2.7e-6, 2^3P 1.7e-5 at Omega 8 -> 10)."""
    cs = _strengths()
    out, _ = cs.table()
    s = out["2^3S"]
    for name, tol in (("D_K2", 3e-7), ("D_K_cross", 3e-7), ("D_K_direct", 3e-9)):
        assert abs(s["quadrature"][name] - s["strengths"][name]["value"]) < tol, name
    p = out["2^3P"]
    assert abs(p["quadrature"]["D_K2"] - p["strengths"]["D_K2"]["value"]) < 5e-6
    # the stored reading is this table
    stored = json.loads((W3 / "el_cross_strengths.json").read_text())["states"]
    for st in ("2^3S", "2^3P"):
        for k, v in out[st]["coefficients"].items():
            assert abs(stored[st]["coefficients"][k] - v) < 1e-12, (st, k)
