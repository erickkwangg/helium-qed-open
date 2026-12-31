"""Tests of rule PT9 (helium/w5/pt9_checkd_ladder_p.py, W5 run 75): rule PT8 again with error ladders that reach
below saturation. Fast: the constants and the code reused from PT8, the fit, the reference level and the common-level
ratio by hand on made-up numbers, the perturbed columns against PT8's arithmetic, check (3b) on made-up records, the
readings on a made-up result, check (1)'s refusal and the refusal to rerun. One slow test runs the whole rule on a small
basis (Omega = 3, order 4, two parts) against PT5's and PT8's own code paths on the same parts. The last tests read
the committed output and are skipped until it exists."""

import copy
import json
import math
import sys
from pathlib import Path

import flint
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt5_checkd_split_p as pt5  # noqa: E402
import pt8_checkd_weights_p as pt8  # noqa: E402
import pt9_checkd_ladder_p as P  # noqa: E402
import pt_split_p as split  # noqa: E402

OUT_JSON = W5 / "pt9_checkd_ladder.json"
OUT_TXT = W5 / "pt9_checkd_ladder_output.txt"


def test_constants_and_code_used_unchanged():
    assert (P.OMEGA, P.ORDER, P.PARTS, P.PREC) == (12, 10, 4, 512)
    assert P.LADDER["M1"] == (1e-17, 1e-16, 1e-15, 1e-14)
    assert P.LADDER["M2"] == tuple(float(f"1e-{k}") for k in range(26, 13, -1))
    assert len(P.LADDER["M2"]) == 13 and P.LADDER["M2"][0] == 1e-26 and P.LADDER["M2"][-1] == 1e-14
    for m in P.MODELS:                                         # PT8's two levels are on both ladders
        assert set(P.PT8_LEVELS) <= set(P.LADDER[m]) and set(P.PT8_LEVELS) == set(pt8.EPS)
    assert (P.DRAWS, P.SEED, P.G_MAX, P.LIMIT_D) == (4, 20261233, 1e-2, 1e-3)
    assert (P.REPRO_TOL, P.LAM_TOL, P.EXACT_TOL, P.SLOPE_RANGE) == (1e-9, 1e-12, 1e-20, (0.9, 2.1))
    assert P.VECTORS == pt8.VECTORS and P.SCALED == pt8.SCALED and P.MODELS == pt8.MODELS
    assert P.pt8 is pt8 and P.pt5 is pt5 and P.PT4_PARTS == pt5.PT4_PARTS and P.PT4_ROW == pt5.PT4_ROW
    assert P.PT5_JSON.exists() and P.PT8_JSON == W5 / "pt8_checkd_weights.json" and P.PT8_JSON.exists()
    assert P.OUT_JSON == OUT_JSON and P.OUT_TXT == OUT_TXT
    assert [P.key(e) for e in P.LADDER["M1"]] == ["1e-17", "1e-16", "1e-15", "1e-14"]


def test_fit_by_hand():
    lv = P.LADDER["M2"]
    meds = [min(1.0, 5e29 * e * e) for e in lv]                # quadratic, saturated from 1e-15 on
    f = P.fit(lv, meds)
    assert (f["e_lo"], f["e_hi"]) == (1e-17, 1e-16)            # 5e-5 and 5e-3: the two largest at most 1e-2
    assert f["slope"] == pytest.approx(2.0, rel=1e-9)
    assert f["eps_lim"] == pytest.approx(math.sqrt(1e-3 / 5e29), rel=1e-9)
    meds = [5e11 * e for e in lv]                              # linear, never saturated: the top two levels
    f = P.fit(lv, meds)
    assert (f["e_lo"], f["e_hi"]) == (1e-15, 1e-14) and f["slope"] == pytest.approx(1.0, rel=1e-9)
    assert f["eps_lim"] == pytest.approx(2e-15, rel=1e-9)
    assert P.fit(lv, [0.5] * len(lv)) is None                   # every level saturated
    assert P.fit(lv, [0.0] * (len(lv) - 1) + [1e-3]) is None    # zero medians do not count
    assert P.fit((1e-16, 1e-14), (1e-6, 1e-4))["slope"] == pytest.approx(1.0, rel=1e-12)   # per decade of eps
    f = P.fit((1e-15, 1e-14), (1e-4, 1e-5))
    assert f["slope"] < 0 and math.isnan(f["eps_lim"])


def test_level_at_and_common_ratio_by_hand():
    f = {"e_hi": 1e-18, "m_hi": 1e-4, "slope": 2.0}
    assert P.level_at(f, 1e-2) == pytest.approx(1e-17, rel=1e-12)
    assert P.level_at(f, 1e-6) == pytest.approx(1e-19, rel=1e-12)
    assert math.isnan(P.level_at({"e_hi": 1e-18, "m_hi": 1e-4, "slope": 0.0}, 1e-3))
    lv = (1e-16, 1e-15, 1e-14)
    assert P.common_ratio(lv, (1e-6, 1e-4, 1e-2), (1e-5, 1e-3, 0.5)) == (1e-15, pytest.approx(0.1))
    assert P.common_ratio(lv, (1e-6, 1e-4, 1e-3), (1e-5, 1e-3, 1e-2)) == (1e-14, pytest.approx(0.1))
    e, r = P.common_ratio(lv, (0.5, 0.6, 0.7), (1e-5, 1e-3, 1e-2))
    assert e is None and math.isnan(r) and P.label(r) == "not formed" and P.label(0.3) == pt8.label(0.3)


def test_perturbed_columns_are_pt8s_arithmetic():
    flint.ctx.prec = 256
    try:
        rng = np.random.default_rng(1)
        sy = pt5.arb_col(rng.standard_normal(5))
        xi, a = rng.standard_normal(5), np.abs(rng.standard_normal(5))
        for e in (1e-15, 1e-20):
            c1, c2 = P.perturbed(sy, "M1", e, xi, a), P.perturbed(sy, "M2", e, xi, a)
            for i in range(5):
                assert c1[i, 0].mid() == (sy[i, 0] * (1 + flint.arb(e) * flint.arb(float(xi[i])))).mid()
                assert c2[i, 0].mid() == (sy[i, 0] + flint.arb(e) * flint.arb(float(xi[i]))
                                          * flint.arb(float(a[i]))).mid()
    finally:
        flint.ctx.prec = 53


def _made_up_family(scale):
    """A made-up family result in PT9's shape: gap = c eps^2 per draw, saturating at 1, the same for each model."""
    vecs = {}
    for k, c in zip(P.VECTORS, (4e27, 2e27, 1.2e26, 4e26, 1.2e27)):
        models = {}
        for m in P.MODELS:
            cm = c * scale * (1.0 if m == "M1" else 1e6)
            per = {}
            for e in P.LADDER[m]:
                draws = [min(1.0, cm * e * e * t) for t in (0.5, 0.9, 1.1, 2.0)]
                per[P.key(e)] = {"draws": draws, "median": float(np.median(draws))}
            models[m] = {"eps": per, "fit": P.fit(P.LADDER[m], [per[P.key(e)]["median"] for e in P.LADDER[m]])}
        vecs[k] = {"lam": 1.0 + c * 1e-30, "models": models}
    return {"vectors": vecs}


def test_readings_and_check_3b_on_a_made_up_result():
    fams = {"3Po": _made_up_family(1.0), "1Po": _made_up_family(2.0)}
    pt5_res = {"families": {"3Po": {"eps_star": 1e-15, "gaps": {"V0a": {"rel": 4e-3}}},
                            "1Po": {"eps_star": 2e-15, "gaps": {"V0a": {"rel": 4e-3}}}}}
    rd = P.readings(fams, pt5_res)
    assert rd["eps_ref_M1"] == 2e-15
    # Y0u's M2 median: (1.0 c) eps^2 x 1e6 (median of 0.9, 1.1); 4e-3 at eps^2 = 4e-3 / (4e33 x scale)
    assert rd["eps_ref_M2"] == pytest.approx(math.sqrt(4e-3 / 4e33), rel=1e-9)
    r = rd["families"]["3Po"]
    assert r["M1"]["ratios"]["Y1"] == pytest.approx(0.06) and r["M1"]["RW"] == "changed"
    assert r["M1"]["ratios"]["Y2"] == pytest.approx(0.2) and r["M1"]["RL"]["Y2"] == "modest"
    assert r["M1"]["RL"]["Y3"] == "unchanged"
    assert r["M1"]["at"]["Y1"] == 1e-15 and r["M2"]["ratios"]["Y1"] == pytest.approx(0.06)
    # Y1: eps_lim (M1) = sqrt(1e-3 / 1.2e26) = 2.9e-15, 1.4 x ref1; (M2) 2.9e-18, 2.9 x ref2: marginal
    assert r["RF"]["Y1"] == "marginal" and r["RF"]["Y0"] == "does not fit"
    good = {"families": {lab: {"vectors": {k: {"lam": v["lam"], "models": {m: {"eps": {
        P.key(e): {"draws": list(v["models"][m]["eps"][P.key(e)]["draws"])} for e in P.PT8_LEVELS}}
        for m in P.MODELS}} for k, v in d["vectors"].items()}} for lab, d in fams.items()}}
    assert P.check_pt8(fams, good)[0]
    bad = copy.deepcopy(good)
    bad["families"]["1Po"]["vectors"]["Y2"]["models"]["M2"]["eps"]["1e-14"]["draws"][3] *= 1 + 1e-8
    assert not P.check_pt8(fams, bad)[0]
    bad = copy.deepcopy(good)
    bad["families"]["3Po"]["vectors"]["Y1"]["lam"] *= 1 + 1e-11
    assert not P.check_pt8(fams, bad)[0]


def test_check_1_refuses_without_the_state(monkeypatch):
    parts = [copy.deepcopy(p) for p in pt5.load_parts()]
    size = sum(p["points"] for p in parts)                     # as test_w5_pt8's: the rule's size only
    monkeypatch.setattr(split.pt.ep, "log_rule", lambda n=8: (np.zeros(size if n == 10 else 0),))
    parts[1]["rule"] = "PT7"
    monkeypatch.setattr(P.pt.sp1, "solve_p", lambda *a, **k: pytest.fail("the state was built"))
    res = P.run(parts=parts, pt4_row=json.loads(P.PT4_ROW.read_text()), log=lambda *a: None)
    assert res["families"] is None and not res["readings_formed"] and res["rule"] == "PT9"
    assert not res["checks"]["(1) PT4's parts"]["passed"]
    assert P.report(res)[-1] == "PT9 forms no reading."


def test_not_rerun(monkeypatch, tmp_path):
    f = tmp_path / "out.txt"
    f.write_text("")
    monkeypatch.setattr(P, "OUT_JSON", tmp_path / "out.json")
    monkeypatch.setattr(P, "OUT_TXT", f)
    monkeypatch.setattr(P, "run", lambda *a, **k: pytest.fail("the rule ran"))
    with pytest.raises(SystemExit, match="not rerun"):
        P.main(["run"])


@pytest.mark.slow
def test_small_basis_end_to_end(monkeypatch):
    """The whole rule on Omega = 3, order 4, two parts (labelled PT4's), against PT5's and PT8's code paths on the
    same parts: checks (1) to (4) hold, PT8's levels repeat PT8's draws, every input exact gives no gap."""
    om, n, K = 3, 4, 2
    parts = [split.run_part(om, n, K, k, log=lambda *a: None) for k in range(K)]
    for p in parts:
        p["rule"] = "PT4"
    row = split.merged_row(parts, log=lambda *a: None)
    for mod in (P, pt8, pt5):
        monkeypatch.setattr(mod, "OMEGA", om)
        monkeypatch.setattr(mod, "ORDER", n)
        monkeypatch.setattr(mod, "PARTS", K)
    ref5 = json.loads(json.dumps(pt5.run(parts=parts, pt4_row=row, log=lambda *a: None), default=float))
    ref8 = json.loads(json.dumps(pt8.run(parts=parts, pt4_row=row, pt5_res=ref5, log=lambda *a: None), default=float))
    res = P.run(parts=parts, pt4_row=row, pt5_res=ref5, pt8_res=ref8, log=lambda *a: None)
    for k in ("(1) PT4's parts", "(2) state", "(3a) Y0u repeats PT5", "(3b) PT8's levels repeat PT8",
              "(4) every input exact"):
        assert res["checks"][k]["passed"], (k, res["checks"][k])
    for lab, d in res["families"].items():
        v = d["vectors"]
        assert d["columns"] == 2 + 4 * (1 + 4 * (4 + 13))
        for k in P.VECTORS:
            assert v[k]["exact_gap"] <= 1e-20
            assert v[k]["lam"] == pytest.approx(ref8["families"][lab]["vectors"][k]["lam"], rel=1e-12)
            for m in P.MODELS:
                assert set(v[k]["models"][m]["eps"]) == {P.key(e) for e in P.LADDER[m]}
    lines = P.report(json.loads(json.dumps(res, default=float)))
    assert lines[0].startswith("W5 run 75: rule PT9") and lines[-1].startswith("Every number here is an estimate")


@pytest.mark.skipif(not OUT_JSON.exists(), reason="PT9's output is not committed yet")
def test_committed_output():
    res = json.loads(OUT_JSON.read_text())
    assert res["rule"] == "PT9" and (res["omega"], res["quadrature_n"], res["N"]) == (12, 10, 910)
    assert res["E"] == json.loads(P.PT4_ROW.read_text())["E"]
    assert res["ladders"] == {m: [P.key(e) for e in P.LADDER[m]] for m in P.MODELS}
    assert set(res["checks"]) == {"(1) PT4's parts", "(2) state", "(3a) Y0u repeats PT5",
                                  "(3b) PT8's levels repeat PT8", "(4) every input exact",
                                  "(5) Rayleigh quotients fall", "(6) fit levels and slopes"}
    assert res["all_checks_pass"] == all(v["passed"] for v in res["checks"].values()) == res["readings_formed"]
    pt5_res = json.loads(P.PT5_JSON.read_text())
    pt8_res = json.loads(P.PT8_JSON.read_text())
    assert P.check_pt8(res["families"], pt8_res)[0] == res["checks"]["(3b) PT8's levels repeat PT8"]["passed"]
    for lab, d in res["families"].items():
        v = d["vectors"]
        assert v["Y0u"]["models"]["M1"]["eps"]["1e-14"]["draws"] == pytest.approx(
            pt5_res["families"][lab]["eps_gaps"]["V7"]["draws"], rel=1e-9)
        for k in P.VECTORS:
            for m in P.MODELS:
                mm = v[k]["models"][m]
                meds = [mm["eps"][P.key(e)]["median"] for e in P.LADDER[m]]
                assert meds == [float(np.median(mm["eps"][P.key(e)]["draws"])) for e in P.LADDER[m]]
                assert mm["fit"] == P.fit(P.LADDER[m], meds)
    if res["readings_formed"]:
        assert json.loads(json.dumps(P.readings(res["families"], pt5_res))) == res["readings"]


@pytest.mark.skipif(not OUT_TXT.exists(), reason="PT9's output is not committed yet")
def test_committed_text_is_the_report():
    res = json.loads(OUT_JSON.read_text())
    assert OUT_TXT.read_text() == "\n".join(P.report(res)) + "\n"
