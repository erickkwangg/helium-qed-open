"""Tests for task R2, the H-B all-order cross-check (helium/allorder-crosscheck/analysis/r2_analysis.py).

They check that the committed output regenerates exactly, that the plan and design script are the
versions fixed in 6c36296, that the gates pass, that the admissible sets follow the plan's rule,
that the decision functions implement plan sections 6.2 to 6.5 (all nine outcome combinations), that
one point of the reconstruction agrees with equations R1-R4 written out again by hand, and that every
classification follows from the reported numbers.
"""

import hashlib
import importlib.util
import json
import pathlib
import subprocess
import sys

import mpmath as mp
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
ADIR = ROOT / "helium" / "allorder-crosscheck" / "analysis"
SCRIPT = ADIR / "r2_analysis.py"
PLAN = ROOT / "helium" / "approaches" / "A3_hb_analysis_plan.md"
DESIGN = ROOT / "helium" / "approaches" / "a3_design.py"
RESULT = ROOT / "helium" / "allorder-crosscheck" / "RESULT.md"

# SHA-256 of the plan and the design script as committed in 6c36296 (before any data were fitted).
PLAN_SHA256 = "906f468268c5fb725fad22a022be45beb8143d7e88a35823c75daff47ab69ac1"
DESIGN_SHA256 = "93c3966ba33d741f80f94cc6686434b19d365ac82f25c9a095ac45acc735093d"


def _load():
    spec = importlib.util.spec_from_file_location("r2_analysis", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


R2 = _load()
STATES = list(R2.STATES)


@pytest.fixture(scope="module")
def r50():
    return R2.analyse(50)


def test_plan_and_design_are_the_fixed_versions():
    assert hashlib.sha256(PLAN.read_bytes()).hexdigest() == PLAN_SHA256
    assert hashlib.sha256(DESIGN.read_bytes()).hexdigest() == DESIGN_SHA256


def test_committed_output_regenerates(tmp_path):
    p = subprocess.run([sys.executable, str(SCRIPT), "--outdir", str(tmp_path)], capture_output=True,
                       text=True, cwd=ROOT, check=True)
    assert p.stdout == (ADIR / "r2_analysis_output.txt").read_text()
    assert (tmp_path / "r2_results.json").read_text() == (ADIR / "r2_results.json").read_text()
    assert (tmp_path / "r2_gnlog.svg").read_text() == (ADIR / "r2_gnlog.svg").read_text()


def test_gates_i1_to_i4_pass():
    ok1, _ = R2.gate_i1()
    ok2, ok3, ok4, _ = R2.gate_i2_i3_i4()
    assert ok1 and ok2 and ok3 and ok4


def test_gate_i5_50_against_80_digits(r50):
    r80 = R2.analyse(80)
    keep = lambda r: dict(primary=r["primary"], cls=r["cls"], V=[R2.vname(k) for k in r["V"]],
                          rows={s: r["res"][s]["rows"] for s in STATES})
    ok, n, worst, _, mismatched = R2.gate_i5(keep(r50), keep(r80))
    assert ok and n > 300 and worst < mp.mpf("1e-30") and not mismatched


def test_design_rerun_and_weights_agree_with_a3_design(r50):
    same_output, design, v_design = R2.design_rerun()
    assert same_output
    assert R2.design_weights_check(r50, design) < mp.mpf("1e-40")
    assert [R2.vname(k) for k in v_design] == [R2.vname(k) for k in r50["V"]]


def test_admissible_sets_follow_the_rule(r50):
    assert len(R2.variants()) == 18
    assert [R2.vname(k) for k in r50["V"]] == ["A-F1", "A-F2", "A-G2", "B-F1"]
    assert [R2.vname(k) for k in r50["V1"]] == ["A-F1", "A-F2", "A-G2", "B-F1", "B-F2", "B-G2", "C-F1"]


def test_outcome_table_all_nine_combinations():
    table = {
        ("disagree", "gap-compatible"): "O1", ("disagree", "gap-excluded"): "O2",
        ("disagree", "gap-undetermined"): "O2", ("in between", "gap-compatible"): "O3",
        ("in between", "gap-excluded"): "O4", ("in between", "gap-undetermined"): "O4",
        ("agree", "gap-excluded"): "O5", ("agree", "gap-compatible"): "O6",
        ("agree", "gap-undetermined"): "O6",
    }
    for (v, g), o in table.items():
        assert R2.outcome(v, g) == o


@mp.workdps(50)
def test_verdict_and_gap_boundaries():
    one, tiny = mp.mpf(1), mp.mpf("1e-30")
    assert R2.verdict(-one, one) == "agree"            # |D| <= U
    assert R2.verdict(one + tiny, one) == "in between"
    assert R2.verdict(3 * one, one) == "in between"    # disagree needs |D| > 3U
    assert R2.verdict(-3 * one - tiny, one) == "disagree"
    # gap test: compatible if |D - D*| <= U + u(D*); excluded if > 3 (U + u(D*))
    assert R2.gap_test(mp.mpf(0), one, -one, 0) == "gap-compatible"
    assert R2.gap_test(mp.mpf(0), one / 2, -one, 0) == "gap-undetermined"
    assert R2.gap_test(mp.mpf(0), one / 4, -one, mp.mpf(0)) == "gap-excluded"


def test_reconstruction_at_one_point_by_hand(r50):
    """2^3S_1 at Z = 10, equations R1-R4 and u_i written out again from the printed table entries."""
    with mp.workdps(50):
        alpha, eh = 1 / mp.mpf("137.035999084"), mp.mpf("27.211386245988")
        x = 10 * alpha
        L = mp.log(1 / x**2)
        g2ph = (mp.mpf("-1.296332") / eh - mp.mpf("-0.04740930") - x**2 * mp.mpf("-0.0427755")) / x**3
        g = mp.mpf("-0.32931") + mp.mpf("0.01687") + g2ph
        g7 = (g - mp.mpf("-0.08975644") * L - mp.mpf("0.1911475") - x * mp.mpf("-0.6514")) / x**2
        gn = (g7 - mp.mpf("0.067317") * L**2 - mp.mpf("-0.48289") * L
              - (mp.mpf(427) / 192 - mp.log(2)) * mp.mpf("-0.211484") * x * L)
        u = (mp.mpf("0.00011") + mp.mpf("0.000005")) / x**2 + mp.mpf("0.000002") / (eh * x**5)
        row = r50["res"]["2^3S_1"]["rows"][0]
        assert row["z"] == 10
        assert abs(row["gnlog"] - gn) < mp.mpf("1e-40")
        assert abs(row["u"] - u) < mp.mpf("1e-40")


def test_targets_as_in_the_plan(r50):
    for s, t in zip(STATES, ("2.778015", "1.795124", "1.457724")):
        assert mp.nstr(r50["res"][s]["T"], 7) == t


@mp.workdps(50)  # the working precision of the analysis
def test_classifications_follow_from_the_numbers(r50):
    for s in STATES:
        p, c = r50["primary"][s], r50["cls"][s]
        assert p["U"] == p["u_data"] + p["u_coef"] + p["u_model"] + p["uT"]
        assert p["D"] == p["b0"] - p["T"]
        assert p["u_model"] == max(p["u_model_twice_F2_F1"], p["u_model_spread"])
        assert c["verdict"] == R2.verdict(p["D"], p["U"])
        assert c["gap"] == R2.gap_test(p["D"], p["U"], p["dstar"], p["udstar"])
    j = r50["cls"]["joint"]
    assert j["D"] == sum(r50["primary"][s]["D"] for s in STATES) / 3
    assert j["U"] == sum(r50["primary"][s]["U"] for s in STATES) / 3
    assert j["outcome"] == R2.outcome(j["verdict"], j["gap"])


def test_reported_result(r50):
    """The numbers and classifications RESULT.md states, rounded as printed there."""
    assert [r50["cls"][s]["verdict"] for s in STATES] == ["in between"] * 3
    assert [r50["cls"][s]["gap"] for s in STATES] == ["gap-compatible"] * 3
    assert [mp.nstr(r50["primary"][s]["D"], 3) for s in STATES] == ["-0.251", "-0.242", "-0.231"]
    assert [mp.nstr(r50["primary"][s]["U"], 3) for s in STATES] == ["0.236", "0.21", "0.219"]
    j = r50["cls"]["joint"]
    assert (j["verdict"], j["gap"], j["outcome"], j["same_sign"]) == ("in between", "gap-compatible", "O3", True)
    assert mp.nstr(j["D"], 3) == "-0.241" and mp.nstr(j["U"], 3) == "0.221"
    # X1 and the Wichmann-Kroll worst case leave the outcome unchanged.
    assert r50["cls1"]["joint"]["outcome"] == "O3"
    assert r50["cls_wk"]["joint"]["outcome"] == "O3"
    assert all(r50["cls_wk"][s]["verdict"] == r50["cls"][s]["verdict"] for s in STATES)
    data = json.loads((ADIR / "r2_results.json").read_text())
    assert data["joint"]["outcome"] == "O3" and data["label"].startswith("exploratory")


def test_result_md_states_the_outcome_and_label():
    text = RESULT.read_text()
    assert "exploratory" in text.lower()
    assert "O3" in text
    assert "6c36296" in text
    for s in ("−0.251", "−0.242", "−0.231", "0.236", "0.210", "0.219"):
        assert s in text


def test_figure_marks_lie_inside_the_plot_areas(r50, tmp_path):
    """The figure cannot be rendered in CI, so check its geometry: every data point, error bar,
    b0 +- U bar and target marker lies inside its panel's plot area, and the SVG is valid XML."""
    import xml.dom.minidom
    geo = R2.svg_figure(r50, tmp_path / "f.svg")
    assert len(geo["placed"]) == 3 * (12 + 2)
    for _, y_lo, y_hi in geo["placed"]:
        assert geo["plot_top"] <= min(y_lo, y_hi) and max(y_lo, y_hi) <= geo["plot_bottom"]
    xml.dom.minidom.parse(str(tmp_path / "f.svg"))
