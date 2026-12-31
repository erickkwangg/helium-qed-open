"""Tests of rule PT8 (helium/w5/pt8_checkd_weights_p.py, W5 run 74): check D's rounding gap at (Omega, order) =
(12, 10) for other test vectors y, from the exact matrices only. Fast: the constants, the readings' arithmetic on
made-up numbers, the bilinear scaling of the gap on a made-up family, check (1)'s refusal and the refusal to rerun.
One slow test runs the whole rule on a small basis (Omega = 3, order 4, two parts) against PT5's own code path on the
same parts. The last tests read the committed output and are skipped until it exists."""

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
import pt8_checkd_weights_p as P  # noqa: E402
import pt_split_p as split  # noqa: E402

OUT_JSON = W5 / "pt8_checkd_weights.json"
OUT_TXT = W5 / "pt8_checkd_weights_output.txt"


def test_constants_and_code_used_unchanged():
    assert (P.OMEGA, P.ORDER, P.PARTS, P.PREC) == (12, 10, 4, 512)
    assert P.EPS == (1e-15, 1e-14) and P.DRAWS == 4 and P.SEED == pt5.SEED_SY == 20261233
    assert (P.SHIFT, P.LIMIT_D, P.REPRO_TOL, P.EXACT_TOL, P.SLOPE_RANGE) == (1.0, 1e-3, 1e-9, 1e-20, (0.9, 2.1))
    assert P.VECTORS == ("Y0u", "Y0", "Y1", "Y2", "Y3") and P.SCALED == ("Y0", "Y1", "Y2", "Y3")
    assert P.MODELS == ("M1", "M2") and P.FAM_LABEL == {"B": "3Po", "C": "1Po"}
    assert P.pt5 is pt5 and P.PT4_PARTS == pt5.PT4_PARTS and P.PT4_ROW == pt5.PT4_ROW
    assert P.PT5_JSON == W5 / "pt5_checkd_split.json" and P.PT5_JSON.exists()
    assert P.OUT_JSON == OUT_JSON and P.OUT_TXT == OUT_TXT


def test_labels_by_hand():
    assert P.label(1.0) == P.label(0.5) == P.label(2.0) == "unchanged"
    assert P.label(0.09) == P.label(10.5) == "changed"
    assert P.label(0.1) == P.label(10.0) == P.label(0.3) == P.label(5.0) == "modest"


def test_slope_and_lim_by_hand():
    p, lim = P.slope_and_lim(1e-6, 1e-4)                       # quadratic: gap = 1e24 eps^2
    assert p == pytest.approx(2.0, rel=1e-12)
    assert lim == pytest.approx(math.sqrt(1e-3 / 1e24), rel=1e-12)
    p, lim = P.slope_and_lim(1e-6, 1e-5)                       # linear: gap = 1e9 eps
    assert p == pytest.approx(1.0, rel=1e-12) and lim == pytest.approx(1e-12, rel=1e-12)
    assert math.isnan(P.slope_and_lim(1e-5, 1e-6)[1])          # a falling gap has no eps_lim


def test_reading_rf_by_hand():
    assert P.reading_rf(1e-13, 1e-13, 1e-14, 1e-14) == "fits"
    assert P.reading_rf(1e-13, 1e-13, 1e-14, 1.01e-14) == "marginal"
    assert P.reading_rf(1e-13, 0.9e-14, 1e-14, 1e-14) == "does not fit"
    assert P.reading_rf(0.9e-14, 1.0, 1e-14, 1e-14) == "does not fit"
    assert P.reading_rf(1e-14, 1e-14, 1e-14, 1e-14) == "marginal"


class _Fam:
    """A made-up family with PT5's Family interface (a small random positive pencil, C-like and B-like)."""

    def __init__(self, n, reduced, seed):
        rng = np.random.default_rng(seed)
        a = rng.standard_normal((n, n))
        s = a @ a.T + n * np.eye(n)
        h = rng.standard_normal((n, n))
        h = h + h.T + 3 * n * np.eye(n)
        self.fam, self.reduced = ("B" if reduced else "C"), reduced
        self.Sa = flint.arb_mat(s.tolist())
        self.E = flint.arb(-1.5)
        self.x = flint.arb_mat([[float(v)] for v in rng.standard_normal(n)])
        self.Sx = self.Sa * self.x
        self.s = (self.x.transpose() * self.Sx)[0, 0]
        H0 = flint.arb_mat(h.tolist())
        if reduced:                    # H x = E S x exactly (symmetric rank-two change), as the state is for B
            v = H0 * self.x - self.Sx * self.E
            xv = (self.x.transpose() * v)[0, 0]
            H0 = (H0 - (v * self.Sx.transpose() + self.Sx * v.transpose()) * (1 / self.s)
                  + self.Sx * self.Sx.transpose() * (xv / (self.s * self.s)))
        self.Ha = H0

    exact_gy = pt5.Family.exact_gy
    forms = pt5.Family.forms


@pytest.mark.parametrize("reduced", [False, True])
def test_scaled_gap_equals_the_gap_of_the_scaled_vector(reduced):
    """scaled_gap with lam on the unscaled columns equals PT5's gap computed directly on lam y's columns."""
    flint.ctx.prec = 256
    try:
        n = 6
        fo = _Fam(n, reduced, 7 if reduced else 8)
        rng = np.random.default_rng(3)
        sa = [pt5.arb_col(rng.standard_normal(n)) for _ in range(2)]
        y = pt5.arb_col(rng.standard_normal(n))
        lam = flint.arb(0.37)
        xi = rng.standard_normal(n)
        sy = fo.exact_gy(y)
        pert = flint.arb_mat([[sy[i, 0] * (1 + flint.arb(1e-3) * flint.arb(float(xi[i])))] for i in range(n)])
        Fm = fo.forms(sa + [sy, pert])
        sc = P.exact_scalars(fo, y, sa, sy)
        ours = P.scaled_gap(Fm, (0, 1), 3, lam, sc, fo, pert)
        ys = y * lam
        sys_ = fo.exact_gy(ys)
        pert_s = pert * lam
        Fs = fo.forms(sa + [sys_, pert_s])
        direct = pt5.gap(Fs, (0, 1), 3, P.exact_scalars(fo, ys, sa, sys_), fo, pert_s)
        assert ours[2] == pytest.approx(direct[2], rel=1e-12) and ours[1] == pytest.approx(direct[1], rel=1e-12)
        exact = P.scaled_gap(Fm, (0, 1), 2, lam, sc, fo, sy)
        assert exact[2] <= 1e-30                               # the identity, exact inputs
    finally:
        flint.ctx.prec = 53


def test_vectors_and_bound_on_a_made_up_family():
    flint.ctx.prec = 256
    try:
        n = 6
        for reduced in (False, True):
            fo = _Fam(n, reduced, 11)
            y0 = pt5.arb_col(np.random.default_rng(5).standard_normal(n))
            v = P.build_vectors(fo, y0)
            assert v["Y0u"] is y0 and v["Y0"] is y0
            for i in range(n):
                assert float(v["Y1"][i, 0].mid()) == pytest.approx(float(y0[i, 0].mid())
                                                                   / math.sqrt(float(fo.Sa[i, i].mid())), rel=1e-12)
            if reduced:                                        # the state removed from Y2 and Y3
                for k in ("Y2", "Y3"):
                    assert abs(float((fo.Sx.transpose() * v[k])[0, 0].mid())) < 1e-60
        Hf, Sf = np.eye(3) * 2.0, np.ones((3, 3))
        a = P.abs_bound(Hf, Sf, -1.5, pt5.arb_col([1.0, -2.0, 0.5]))
        assert np.allclose(a, 3 * ((np.abs(Hf) + 1.5 * np.abs(Sf)) @ np.array([1.0, 2.0, 0.5])))
    finally:
        flint.ctx.prec = 53


def test_check_1_refuses_without_the_state(monkeypatch):
    parts = [copy.deepcopy(p) for p in pt5.load_parts()]
    size = sum(p["points"] for p in parts)                     # as test_w5_pt5's fixture: the rule's size only
    monkeypatch.setattr(split.pt.ep, "log_rule", lambda n=8: (np.zeros(size if n == 10 else 0),))
    parts[2]["rule"] = "PT3"
    monkeypatch.setattr(P.pt.sp1, "solve_p", lambda *a, **k: pytest.fail("the state was built"))
    res = P.run(parts=parts, pt4_row=json.loads(P.PT4_ROW.read_text()), log=lambda *a: None)
    assert res["families"] is None and not res["readings_formed"]
    assert not res["checks"]["(1) PT4's parts"]["passed"]


def test_not_rerun(monkeypatch, tmp_path):
    f = tmp_path / "out.json"
    f.write_text("{}")
    monkeypatch.setattr(P, "OUT_JSON", f)
    monkeypatch.setattr(P, "OUT_TXT", tmp_path / "out.txt")
    monkeypatch.setattr(P, "run", lambda *a, **k: pytest.fail("the rule ran"))
    with pytest.raises(SystemExit, match="not rerun"):
        P.main(["run"])


@pytest.mark.slow
def test_small_basis_end_to_end(monkeypatch):
    """The whole rule on Omega = 3, order 4, two parts (labelled PT4's), against PT5's code path on the same parts:
    check (3) holds, every input exact gives no gap, Y0u's M1 gaps are PT5's, the readings form."""
    om, n, K = 3, 4, 2
    parts = [split.run_part(om, n, K, k, log=lambda *a: None) for k in range(K)]
    for p in parts:
        p["rule"] = "PT4"
    row = split.merged_row(parts, log=lambda *a: None)
    for mod in (P, pt5):
        monkeypatch.setattr(mod, "OMEGA", om)
        monkeypatch.setattr(mod, "ORDER", n)
        monkeypatch.setattr(mod, "PARTS", K)
    ref = pt5.run(parts=parts, pt4_row=row, log=lambda *a: None)
    res = P.run(parts=parts, pt4_row=row, pt5_res=json.loads(json.dumps(ref, default=float)), log=lambda *a: None)
    for k in ("(1) PT4's parts", "(2) state", "(3) Y0u repeats PT5", "(4) every input exact"):
        assert res["checks"][k]["passed"], (k, res["checks"][k])
    for lab, d in res["families"].items():
        v = d["vectors"]
        assert v["Y0u"]["lam"] == 1.0 and v["Y0"]["max_abs_y"] == v["Y0u"]["max_abs_y"]
        for k in P.VECTORS:
            assert v[k]["exact_gap"] <= 1e-20
            assert v[k]["models"]["M2"]["eps"]["1e-14"]["median"] >= 0
        for k in P.SCALED:                                     # the corrections have the rows' size after scaling
            assert v[k]["scale_after"] >= d["T_plain_max"]
        assert v["Y0u"]["cancellation_ratio"] >= 1.0 - 1e-12
        assert v["Y0u"]["models"]["M1"]["eps"]["1e-15"]["draws"] == pytest.approx(
            ref["families"][lab]["eps_gaps"]["V6"]["draws"], rel=1e-9)
    lines = P.report(res)
    assert lines[0].startswith("W5 run 74: rule PT8") and lines[-1].startswith("Every number here is an estimate")


@pytest.mark.skipif(not OUT_JSON.exists(), reason="PT8's output is not committed yet")
def test_committed_output():
    res = json.loads(OUT_JSON.read_text())
    assert res["rule"] == "PT8" and (res["omega"], res["quadrature_n"], res["N"]) == (12, 10, 910)
    pt4 = json.loads(P.PT4_ROW.read_text())
    assert res["E"] == pt4["E"]
    assert set(res["checks"]) == {"(1) PT4's parts", "(2) state", "(3) Y0u repeats PT5", "(4) every input exact",
                                  "(5) Rayleigh quotients fall", "(6) slopes"}
    assert res["all_checks_pass"] == all(v["passed"] for v in res["checks"].values()) == res["readings_formed"]
    pt5_res = json.loads(P.PT5_JSON.read_text())
    for lab, d in res["families"].items():
        v = d["vectors"]
        assert v["Y0u"]["models"]["M1"]["eps"]["1e-14"]["draws"] == pytest.approx(
            pt5_res["families"][lab]["eps_gaps"]["V7"]["draws"], rel=1e-9)
        for k in P.VECTORS:
            for m in P.MODELS:
                mm = v[k]["models"][m]
                med = [mm["eps"][e]["median"] for e in ("1e-15", "1e-14")]
                assert med == [float(np.median(mm["eps"][e]["draws"])) for e in ("1e-15", "1e-14")]
                p, lim = P.slope_and_lim(*med)
                assert mm["slope"] == pytest.approx(p, rel=1e-12)
                assert mm["eps_lim"] == pytest.approx(lim, rel=1e-12) or (math.isnan(lim) and math.isnan(mm["eps_lim"]))
    if res["readings_formed"]:
        rd = P.readings(res["families"], pt5_res)
        assert json.loads(json.dumps(rd)) == res["readings"]


@pytest.mark.skipif(not OUT_TXT.exists(), reason="PT8's output is not committed yet")
def test_committed_text_is_the_report():
    res = json.loads(OUT_JSON.read_text())
    assert OUT_TXT.read_text() == "\n".join(P.report(res)) + "\n"
