"""Tests of rule SP4 (helium/w5/sp4_shr_p.py, W5 run 48): S_HR of 2^3P in run 47's "both" form, each row the sum of
parts over the quadrature points.

Fast tests use a truncated quadrature rule (monkeypatched), so that splitting a row into parts can be checked against
the whole row in seconds; the values there mean nothing, the identity "parts add up to the whole" is what is tested.
The slow test rebuilds a committed row from its committed parts."""

import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sp4_shr_p as s4  # noqa: E402
import pfree_trial as pf  # noqa: E402
import ea_prime as ep  # noqa: E402


def truncated_rule(n_keep=9000):
    """The first n_keep points of the order-4 log rule (its weights unchanged)."""
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


@pytest.fixture(scope="module")
def small_rule():
    return truncated_rule()


def test_chunk_starts_partition():
    for n_points, chunk, of in ((2180464, 1500, 4), (4259960, 1500, 4), (10, 3, 3), (9000, 1000, 5), (7, 10, 2)):
        C = -(-n_points // chunk)
        seen = []
        for k in range(of):
            starts, (lo, hi), C2 = s4.chunk_starts(n_points, chunk, k, of)
            assert C2 == C
            assert starts == [i * chunk for i in range(lo, hi)]
            seen += list(range(lo, hi))
        assert seen == list(range(C))
    # the production rows: 1454 chunks at order 8, 2840 at order 10 (NOTES 57)
    assert s4.chunk_starts(2180464, 1500, 0, 4)[2] == 1454
    assert s4.chunk_starts(4259960, 1500, 3, 4)[1] == (2130, 2840)


def test_rule_constants():
    assert s4.PRODUCTION == [(8, 8, 1500), (8, 10, 1500), (10, 8, 1500)]
    assert s4.VALUE_ROW == (10, 8, 1500) and s4.K_PARTS == 4 and s4.NOISE_DRAWS == 3
    assert pf.VARIANTS["both"] == (1, 1) and pf.KAPPA == 8 and pf.NOISE_EPS == 1e-13
    sp3 = json.loads((W5 / "sp3_value.json").read_text())
    assert (s4.SP3_VALUE, s4.SP3_U) == (float(sp3["S_HR"]), float(sp3["u"]))


def test_parts_add_up_to_the_whole_row(monkeypatch, small_rule, tmp_path):
    """With a truncated rule: the row from 5 parts equals the whole row to rounding, every form; the first noise
    draw of the split row is the trial's own draw; with the same vectors, noise_draws=3 leaves the trial's columns
    bit for bit and its first draw equals noise_change_both exactly."""
    monkeypatch.setattr(ep, "log_rule", lambda n: small_rule)
    om, n, ch, of = 1, 4, 1000, 5
    st, S, H = pf.sp1.solve_p(om)
    y = np.random.default_rng(pf.Y_SEED).standard_normal(len(st.basis))
    vec = pf.vectors_free(st, st.energy.mid(), n=n, chunk=ch, y=y)
    whole = pf.trial_row(om, n=n, chunk=ch)
    again = pf.trial_row(om, n=n, chunk=ch, vectors=vec, noise_draws=3)
    for f in ("both", "ket", "bra", "Q_only"):
        assert again["forms"][f] == whole["forms"][f]
    assert again["noise_changes_both"][0] == whole["noise_change_both"]
    assert "noise_changes_both" not in whole
    for k in range(of):
        s4.part_file(om, n, ch, k, of, tmp_path).write_text(json.dumps(s4.run_part(om, n, ch, k, of)) + "\n")
    row = s4.combine(om, n, ch, of=of, parts_dir=tmp_path)
    assert row["sp4_parts"]["check"] == "parts 0..4 of 5 cover chunks 0..8 once"
    for f in ("both", "ket", "bra", "Q_only"):
        a, b = row["forms"][f]["value"], whole["forms"][f]["value"]
        assert abs(a - b) <= 1e-9 * max(1.0, abs(b)), (f, a, b)
    for f in ("S_HR_pwave", "S_HR_SP1_form", "S_HR_weak", "S_HR_plain"):
        assert abs(float(row[f]) - float(whole[f])) <= 1e-9 * max(1.0, abs(float(whole[f])))
    assert len(row["noise_changes_both"]) == 3
    assert abs(row["H_R"] - float(np.dot([float(v.mid()) for v in st.x], vec[0])) / float(st.s.mid())) < 1e-12


def _fake_row(omega, n, both, noise=(1e-6, -2e-6, 5e-7), sp3=None):
    sp3 = sp3 or {}
    return {"omega": omega, "quadrature_n": n, "chunk": 1500, "N": 1, "E": "-2.1",
            "forms": {f: {"value": both + i * 1e-3, "asymmetry": 0.0} for i, f in enumerate(s4.FORMS)},
            "noise_changes_both": list(noise), "norm_ratio": 1 + 1e-9, "checkC3_rel": 1e-6, "checkC4_gPq_rel": 1e-8,
            "checkC4_gPU_rel": 1e-9, "checkC4_lap_rel": -1e-9, "checkD2_dev": 1e-4, "checkD2_scale": 1e10,
            "ortho_check": 1e-20, "S_HR_pwave": f"{sp3.get('pw', 190.0):.12f}", "S_HR_SP1_form": f"{sp3.get('s1', 190.1):.12f}",
            "S_HR_weak": "190.0", "S_HR_plain": "180.0", "H_R": -1.9673, "H_R_prime": 63.277,
            "sp4_parts": {"of": 4, "check": "parts 0..3 of 4 cover chunks 0..1453 once", "E_parts": "-2.1", "N_parts": 1}}


def _fake_sp3(pw=190.0, s1=190.1):
    return {"S_HR_pwave": f"{pw:.12f}", "S_HR_SP1_form": f"{s1:.12f}", "H_R": "-1.967300000000",
            "H_R_prime": "63.277000000000", "noise_changes": [1e-6, 2e-6]}


def test_rule_arithmetic_on_made_up_rows():
    rows = {(8, 8, 1500): _fake_row(8, 8, 190.7990), (8, 10, 1500): _fake_row(8, 10, 190.7991),
            (10, 8, 1500): _fake_row(10, 8, 190.7985)}
    sp3 = {k: _fake_sp3() for k in s4.PRODUCTION}
    res = s4.apply_rule(rows, sp3)
    assert all(res["checks"].values()), res
    assert res["value"] == 190.7985
    parts = res["u_parts"]
    assert math.isclose(parts["omega_step_x2"], 2 * 5e-4, rel_tol=1e-9)     # float steps of numbers near 190
    assert math.isclose(parts["order_step_x2"], 2 * 1e-4, rel_tol=1e-9)
    assert parts["noise"] == 2e-6 and parts["half_asymmetry"] == 0.0
    assert res["u"] == sum(parts.values())
    assert math.isclose(res["u"], 1e-3 + 2e-4 + 2e-6, rel_tol=1e-9)


@pytest.mark.parametrize("breaker", ["norm", "sp3", "hr", "c3", "c4", "d2", "noise", "parts", "missing"])
def test_rule_gives_no_value_when_a_check_fails(breaker):
    rows = {(8, 8, 1500): _fake_row(8, 8, 190.7990), (8, 10, 1500): _fake_row(8, 10, 190.7991),
            (10, 8, 1500): _fake_row(10, 8, 190.7985)}
    sp3 = {k: _fake_sp3() for k in s4.PRODUCTION}
    r = rows[(8, 10, 1500)]
    if breaker == "norm":
        r["norm_ratio"] = 1 + 2e-6
    elif breaker == "sp3":
        r["S_HR_pwave"] = f"{190.0 + 3e-6:.12f}"          # beyond the committed row's largest noise change, 2e-6
    elif breaker == "hr":
        r["H_R"] = -1.9673 * (1 + 2e-9)
    elif breaker == "c3":
        r["checkC3_rel"] = 2e-3
    elif breaker == "c4":
        r["checkC4_lap_rel"] = -2e-5
    elif breaker == "d2":
        r["checkD2_dev"] = 2e-9 * r["checkD2_scale"]
    elif breaker == "noise":
        rows[(10, 8, 1500)]["noise_changes_both"] = [0.0, 2.0, 0.0]
    elif breaker == "parts":
        r["sp4_parts"]["E_parts"] = "-2.2"
    elif breaker == "missing":
        del rows[(8, 8, 1500)]
    res = s4.apply_rule(rows, sp3)
    assert res["value"] is None
    assert "u" not in res


def test_sp5_changes_only_check_5s_tolerance():
    """SP5 = SP4 with |D2| <= 1e-4 of its scale (SP4: 1e-9); everything else the same."""
    assert s4.TOL_D2_RULE == {"SP4": 1e-9, "SP5": 1e-4}
    rows = {(8, 8, 1500): _fake_row(8, 8, 190.7990), (8, 10, 1500): _fake_row(8, 10, 190.7991),
            (10, 8, 1500): _fake_row(10, 8, 190.7985)}
    sp3 = {k: _fake_sp3() for k in s4.PRODUCTION}
    rows[(10, 8, 1500)]["checkD2_dev"] = -3.1e-6 * rows[(10, 8, 1500)]["checkD2_scale"]   # as in the committed row
    r4, r5 = s4.apply_rule(rows, sp3, rule="SP4"), s4.apply_rule(rows, sp3, rule="SP5")
    assert r4["value"] is None and not r4["checks"]["5_d2_ortho"]
    assert r5["value"] == 190.7985 and all(r5["checks"].values())
    assert {k: v for k, v in r4.items() if k not in ("value", "checks")} == \
        {k: v for k, v in r5.items() if k not in ("value", "checks", "u")}
    rows[(8, 8, 1500)]["checkD2_dev"] = 2e-4 * rows[(8, 8, 1500)]["checkD2_scale"]
    assert s4.apply_rule(rows, sp3, rule="SP5")["value"] is None


def test_parts_check_rejects_bad_sets():
    good = [{"part": k, "of": 3, "chunk_range": list(r), "n_chunks": 7, "N": 8, "E": "-2.1", "n_points": 70,
             "omega": 1, "quadrature_n": 4, "chunk": 10} for k, r in enumerate(((0, 2), (2, 4), (4, 7)))]
    assert s4.parts_check(good, 3)[0]
    assert not s4.parts_check(good[:2], 3)[0]
    bad = json.loads(json.dumps(good))
    bad[1]["chunk_range"] = [1, 4]
    assert not s4.parts_check(bad, 3)[0]
    bad = json.loads(json.dumps(good))
    bad[2]["E"] = "-2.2"
    assert not s4.parts_check(bad, 3)[0]
    bad = json.loads(json.dumps(good))
    bad[0]["of"] = 4
    assert not s4.parts_check(bad, 3)[0]


def _committed_rows():
    return {k: s4.row_file(*k) for k in s4.PRODUCTION if s4.row_file(*k).exists()}


def test_committed_parts_cover_their_rows():
    for (om, n, ch) in _committed_rows():
        parts = [json.loads(s4.part_file(om, n, ch, k, s4.K_PARTS).read_text()) for k in range(s4.K_PARTS)]
        ok, msg = s4.parts_check(parts)
        assert ok, msg
        assert all(p["threads"] == "1" for p in parts)
        row = json.loads(s4.row_file(om, n, ch).read_text())
        assert row["sp4_parts"]["check"] == msg and row["E"] == parts[0]["E"] and row["N"] == parts[0]["N"]


@pytest.mark.parametrize("rule", ["SP4", "SP5"])
def test_committed_value_reproduced(rule):
    value_file, output_file = s4.VALUE_FILES[rule]
    if not value_file.exists():
        pytest.skip(f"rule {rule} not applied yet")
    res, lines = s4.value(write=False, rule=rule)
    stored = json.loads(value_file.read_text())
    assert stored["rule"] == rule and stored["checks"] == res["checks"]
    assert stored["value"] == res["value"] and stored.get("u") == res.get("u")
    assert output_file.read_text() == "\n".join(lines) + "\n"


@pytest.mark.slow
def test_committed_row_rebuilt_from_its_parts():
    """combine() on the committed parts of the (8, 8, 1500) row gives the committed row (about 2 minutes)."""
    f = s4.row_file(8, 8, 1500)
    if not f.exists():
        pytest.skip("row (8, 8, 1500) not committed yet")
    row = s4.combine(8, 8, 1500)
    stored = json.loads(f.read_text())
    for fm in s4.FORMS:       # a few dot products go through BLAS, so allow rounding on another machine
        assert abs(row["forms"][fm]["value"] - stored["forms"][fm]["value"]) <= 1e-12 * abs(stored["forms"][fm]["value"])
    for a, b in zip(row["noise_changes_both"], stored["noise_changes_both"]):
        assert abs(a - b) <= 1e-3 * abs(b) + 1e-12
