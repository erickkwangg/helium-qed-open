"""Tests for task H1 (exploratory, D-003): helium/allorder-crosscheck/h1/h1_analysis.py.

They check that the committed output regenerates exactly, that the plan is the committed one,
that the per-contribution split of the alpha-expansion coefficients sums to the published totals,
that the alpha^7 total reproduces R2, that the decomposition is additive, that the joint fit does
not depend on the c71 convention, and the two uncertainty rules by hand.
"""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path

import mpmath as mp
import pytest

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "helium" / "allorder-crosscheck" / "h1"
PLAN_SHA256 = "118bace3be312848761be6fdbd77d148384fabb2ea355b5b6819619d10c5e228"  # commit a28b8e5


def load(name):
    spec = importlib.util.spec_from_file_location(name, DIR / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@pytest.fixture(scope="module")
def h1():
    return load("h1_analysis")


@pytest.fixture(scope="module")
def res(h1):
    return h1.analyse(50)


def setup_state(h1, state):
    mp.mp.dps = 50
    pts, P = h1.params(state)
    alpha = 1 / mp.mpf(h1.R2.ALPHA_INV["CODATA 2018"])
    eh = mp.mpf(h1.R2.E_H_EV)
    return pts, P, alpha, eh


def test_plan_is_the_committed_version():
    assert hashlib.sha256((DIR / "PLAN.md").read_bytes()).hexdigest() == PLAN_SHA256


def test_output_regenerates_exactly(h1, tmp_path):
    h1.main(outdir=tmp_path)
    for name in ("h1_output.txt", "h1_results.json"):
        assert (tmp_path / name).read_text() == (DIR / name).read_text(), name


def test_split_sums_to_published_totals(h1):
    for state in h1.STATES:
        pts, P, alpha, eh = setup_state(h1, state)
        for conv in h1.CONVENTIONS:
            for c71N in (0, mp.mpf("0.3")):
                sp, _ = h1.split(state, P, conv, c71N)
                v = {k: P[k][0] for k in P}
                tot = {"a51": v["a51"], "a50": v["a50"], "a60": v["a60"], "c72": v["c1(7,2)"],
                       "c71": v["c1(7,1)"], "c81": h1.R2.c81_factor() * v["delta1"]}
                for k, t in tot.items():
                    s = sp["SE"][k] + sp["VP"][k] + sp["N"][k]
                    assert abs(s - t) < mp.mpf("1e-45"), (state, conv, k)
                    assert abs(sp["TOT"][k] - t) < mp.mpf("1e-45")


def test_split_identities_and_sources(h1, res):
    for state, chk in res["checks"].items():
        assert abs(chk["a51 - 4 delta1/(3 pi)"]) <= chk["rounding allowance for a51 check"]
        assert abs(chk["(4/3)(19/30) - (10/9 - 4/15)"]) < mp.mpf("1e-45")
        assert chk["427/96 - (139/32 + 5/48)"] == 0
        assert abs(chk["c81/delta1 - (427/96 - 2 ln2)/2"]) < mp.mpf("1e-45")
        # l0 against hydrogenic Bethe logs from YPP19's A40: within the roundings (5e-9 + 3/4 * 2 * 5e-10)
        assert abs(chk["l0 - l0 from YPP19 A40 (density-weighted hydrogenic Bethe logs)"]) < mp.mpf("6e-9")
    # the per-state alpha^5 two-photon part does not depend on J (spin-independent Araki-Sucher term)
    a = res["states"]["2^3P_0"]["split"]["P-N"]["N"]["a50"]
    b = res["states"]["2^3P_2"]["split"]["P-N"]["N"]["a50"]
    assert abs(a - b) < mp.mpf("1e-6")


def test_inputs_match_their_printed_strings():
    for r in csv.DictReader(open(DIR / "h1_inputs.csv", newline="")):
        digits = (r["printed"].replace("\\,", "").replace("x", "").replace("$", "")
                  .replace("(m/m_r)", "").strip())
        assert digits == r["value"]
    assert (DIR / "h1_quotes_output.txt").read_text().rstrip().endswith("0 problems")


@pytest.mark.skipif(not os.environ.get("H1_ARXIV"), reason="arXiv sources not on disk (set H1_ARXIV)")
def test_quotes_on_cited_lines():
    q = load("h1_quotes")
    text, bad = q.main(os.environ["H1_ARXIV"])
    assert bad == 0
    assert text == (DIR / "h1_quotes_output.txt").read_text()


def test_alpha7_total_reproduces_r2(res):
    r2 = json.loads((ROOT / "helium" / "allorder-crosscheck" / "analysis" / "r2_results.json").read_text())
    for state in res["states"]:
        for form in ("F1", "F2", "F3"):
            mine = res["states"][state]["a7"]["fits"][("A", form)]["b0"]
            theirs = mp.mpf(r2["states"][state]["fits"][f"A-{form}"]["b0"])
            assert abs(mine - theirs) < mp.mpf("1e-20"), (state, form)


def test_decomposition_is_additive(res):
    for state, st in res["states"].items():
        for key, d in st["a7"]["decomp"].items():
            conv, rng, form = key
            b0 = st["a7"]["fits"][(rng, form)]["b0"]
            assert abs(d["SE"] + d["VP"] + d["N"] - b0) < mp.mpf("1e-40")
            assert abs(d["R"] - d["SE"] - d["VP"]) < mp.mpf("1e-40")
            assert abs(d["TOT"] - b0) < mp.mpf("1e-40")


def test_joint_fit_does_not_depend_on_the_c71_convention(h1):
    for state in ("2^3S_1", "2^3P_0"):
        pts, P, alpha, eh = setup_state(h1, state)
        rows0, _, _ = h1.points(state, pts, P, alpha, eh, c71N=0)
        rows1, _, _ = h1.points(state, pts, P, alpha, eh, c71N=mp.mpf("0.25"))
        j0, j1 = h1.joint_fit(rows0, "A", 2), h1.joint_fit(rows1, "A", 2)
        assert abs(j0["b0"] - j1["b0"]) < mp.mpf("1e-35")
        assert abs((j0["beta"] - j1["beta"]) - mp.mpf("0.25")) < mp.mpf("1e-35")
        # moving c71 between the groups changes the per-group G_nlog by exactly -/+ c71N * L
        for r0, r1 in zip(rows0, rows1):
            assert abs(r1["gnlog"]["N"] - r0["gnlog"]["N"] + mp.mpf("0.25") * r0["L"]) < mp.mpf("1e-40")
            assert abs(r1["gnlog"]["TOT"] - r0["gnlog"]["TOT"]) < mp.mpf("1e-40")


def test_rules_by_hand(res):
    a7 = res["states"]["2^3S_1"]["a7"]
    f1, f2, f3 = (a7["fits"][("A", F)] for F in ("F1", "F2", "F3"))
    D = f2["b0"] - a7["T"]
    r = a7["rules"]["F2"]
    U_r2 = f2["u_data"] + f2["u_coef"] + 2 * abs(f2["b0"] - f1["b0"]) + a7["u_T"]
    U_alt = mp.sqrt(f2["sigma"] ** 2 + (f3["b0"] - f2["b0"]) ** 2) + f2["u_coef"] + a7["u_T"]
    assert abs(r["R2"]["U"] - U_r2) < mp.mpf("1e-40")
    assert abs(r["ALT"]["U"] - U_alt) < mp.mpf("1e-40")
    for rule, U in (("R2", U_r2), ("ALT", U_alt)):
        expect = "agree" if abs(D) <= U else ("disagree" if abs(D) > 3 * U else "in between")
        assert r[rule]["verdict"] == expect


def test_per_point_two_photon_matches_r2(h1):
    """G_2ph and the total G_2elQED per point equal R2's reconstruction R1-R2."""
    for state in h1.STATES:
        pts, P, alpha, eh = setup_state(h1, state)
        rows, _, _ = h1.points(state, pts, P, alpha, eh)
        r2rows, _ = h1.R2.reconstruct(pts, P, alpha, eh)
        for a, b in zip(rows, r2rows):
            assert abs(a["G"]["N"] - b["g2ph"]) < mp.mpf("1e-40")
            assert abs(a["G"]["TOT"] - b["g2el"]) < mp.mpf("1e-40")
            assert abs(a["gnlog"]["TOT"] - b["gnlog"]) < mp.mpf("1e-38")
            assert abs(a["U"]["TOT"] / a["x"] ** 2 - b["u"]) < mp.mpf("1e-40")


def test_d6_data_follow_the_plan(h1):
    """PLAN.md section 3: y6 = (G - a51 L - a50)/x - x (c72 L^2 + c71 L), c71 only where known;
    the c81-subtracted variant differs by exactly x^2 c81 L."""
    state = "2^3P_0"
    pts, P, alpha, eh = setup_state(h1, state)
    rows, sp, _ = h1.points(state, pts, P, alpha, eh)
    r = rows[3]
    x, L = r["x"], r["L"]
    for g in h1.GROUPS:
        c = sp[g]
        y = (r["G"][g] - c["a51"] * L - c["a50"]) / x - x * c["c72"] * L**2
        if g in ("VP", "TOT"):
            y -= x * c["c71"] * L
        assert abs(r["y6"][g] - y) < mp.mpf("1e-40"), g
        assert abs(r["y6"][g] - r["y6c"][g] - x**2 * c["c81"] * L) < mp.mpf("1e-40"), g


def test_joint_fit_recovers_synthetic_parameters(h1):
    """Exact synthetic data y_R = pR(x) - c L, y_N = pN(x) + c L: JF must return pR(0) + pN(0) and c."""
    state = "2^3S_1"
    pts, P, alpha, eh = setup_state(h1, state)
    rows, _, _ = h1.points(state, pts, P, alpha, eh)
    c = mp.mpf("-0.137")
    pR, pN = (mp.mpf("2.1"), mp.mpf("-0.4"), mp.mpf("1.3")), (mp.mpf("0.35"), mp.mpf("0.9"), mp.mpf("-2.2"))
    for r in rows:
        x, L = r["x"], r["L"]
        r["gnlog"] = dict(r["gnlog"], R=pR[0] + pR[1] * x + pR[2] * x**2 - c * L,
                          N=pN[0] + pN[1] * x + pN[2] * x**2 + c * L)
    j = h1.joint_fit(rows, "A", 2)
    assert abs(j["b0"] - (pR[0] + pN[0])) < mp.mpf("1e-35")
    assert abs(j["beta"] - c) < mp.mpf("1e-35")
    assert abs(j["b0R"] - pR[0]) < mp.mpf("1e-35")
