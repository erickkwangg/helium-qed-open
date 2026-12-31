"""Tests of rule SP9 (helium/w5/sp9_shr_p_chunk.py, W5 run 55): SP8's Omega = 12 row of S_HR(2^3P) again with the
chunk size 1000 instead of 1500, which measures the rounding of its long-double sums (a measurement, no value).

Fast tests use a small basis and a truncated quadrature rule (monkeypatched, as tests/test_w5_sp8.py does): there a
change of the chunk size must change the long-double sums only by rounding. The rule's measurement, reading and
checks are tested on made-up rows built from SP8's committed row. Once SP9's row is committed, its parts, its row
and its reading are checked too."""

import copy
import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sp9_shr_p_chunk as s9  # noqa: E402
import sp8_shr_p_omega12 as s8  # noqa: E402
import sp6_shr_p_ld as s6  # noqa: E402
import sp4_shr_p as s4  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROW = s9.row_file().exists() and s9.READING_FILE.exists()


def truncated_rule(n_keep=9000):
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


@pytest.fixture(scope="module")
def two_chunkings(tmp_path_factory):
    """Four parts and the row at Omega = 2 on a truncated order-4 rule, at chunk 1000 and at chunk 700."""
    mp = pytest.MonkeyPatch()
    rule = truncated_rule()
    mp.setattr(ep, "log_rule", lambda n: rule)
    out = {}
    for ch in (1000, 700):
        d = tmp_path_factory.mktemp("sp9_%d" % ch)
        om, n, of = 2, 4, 4
        for k in range(of):
            s6.part_file(om, n, ch, k, of, d).write_text(json.dumps(s6.run_part(om, n, ch, k, of)) + "\n")
        parts = [json.loads(s6.part_file(om, n, ch, k, of, d).read_text()) for k in range(of)]
        out[ch] = (s6.combine(om, n, ch, of, parts_dir=d, noise_ld=True), parts)
    mp.undo()
    return out


def test_rule_constants():
    assert s9.ROW == (12, 8, 1000) and s9.SP8_ROW == s8.ROW == (12, 8, 1500)
    assert s9.N_ROW == 910 and s9.K_PARTS == 4
    assert (s9.A_FRACTION, s9.B_FRACTION) == (0.1, 0.5) and s9.MODEL_EPS == 1e-16
    assert (s9.TOL_NORM, s9.TOL_H, s9.TOL_C3, s9.TOL_C4) == (1e-6, 1e-9, 1e-3, 1e-5)
    assert s9.row_file().name == "omega12_n8_chunk1000.json" and s9.ROWS_DIR.name == "sp9_rows"


def test_chunk_size_changes_only_the_rounding(two_chunkings):
    """At a small, well-conditioned basis the two chunkings give the same row to rounding, and the sums differ in
    some components (the order of the additions changed)."""
    (row_a, parts_a), (row_b, parts_b) = two_chunkings[1000], two_chunkings[700]
    assert row_a["N"] == row_b["N"] and row_a["E"] == row_b["E"]
    for f in s9.FORMS:
        a_, b_ = row_a["forms"][f]["value"], row_b["forms"][f]["value"]
        assert abs(a_ - b_) <= 1e-12 * abs(b_), f
    assert abs(row_a["H_R"] - row_b["H_R"]) <= 1e-14 * abs(row_b["H_R"])
    comp = s9.component_rounding(parts_a, parts_b)
    assert comp["basis_vectors"]["n_differ"] > 0 and comp["basis_vectors"]["n"] == 13 * row_a["N"]
    for k in ("Af", "Bf"):
        assert comp[k]["n"] == row_a["N"] and comp[k]["nonzero"] is True
        assert comp[k]["max_rel"] < 1e-15 and comp[k]["rms_rel"] <= comp[k]["max_rel"]
    assert comp["mantissa_bits"] == [64] and comp["arithmetic"] == ["longdouble"]
    same = s9.component_rounding(parts_a, parts_a)
    assert same["basis_vectors"]["n_differ"] == 0 and same["Af"]["rms_rel"] == 0 and same["Bf"]["max_rel"] == 0


def test_rhs_is_trial_rows_af_bf(two_chunkings):
    """rhs gives trial_row's Af and Bf: the "both" smooth part of the row from them, by sh1_shr.gram."""
    import sh1_shr as sh
    import sp1_shr_p as sp1
    row, parts = two_chunkings[1000]
    af, bf = s9.rhs(s6.add_parts(parts))
    st, S, H = sp1.solve_p(2)
    G, means, ortho = sh.gram(S, H, st.x, st.energy, [af, bf])
    assert 0.5 * (G[1][0] + G[0][1]) == pytest.approx(row["forms"]["both"]["smooth"], rel=1e-13)


def _sp8():
    sp8_row = json.loads(s6.row_file(*s9.SP8_ROW, d=s9.SP8_ROWS).read_text())
    sp8_val = json.loads(s9.SP8_VALUE_FILE.read_text())
    return sp8_row, sp8_val


def _made_up(delta=1e-6, rho=1e-18):
    """SP8's committed row relabelled as a chunk-1000 row with its "both" value moved by delta, and a made-up
    component comparison (not real values)."""
    sp8_row, sp8_val = _sp8()
    row = copy.deepcopy(sp8_row)
    row["chunk"] = 1000
    row["forms"]["both"]["value"] += delta
    row["sp6_parts"]["check"] = "parts 0..3 of 4 cover chunks 0..2180 once"
    comp = {"Af": {"n": 910, "nonzero": True, "rms_rel": rho, "max_rel": 10 * rho, "n_differ": 900},
            "Bf": {"n": 910, "nonzero": True, "rms_rel": rho / 2, "max_rel": 5 * rho, "n_differ": 900},
            "basis_vectors": {"n_differ": 11000, "n": 11830}, "mantissa_bits": [64], "arithmetic": ["longdouble"]}
    return row, sp8_row, sp8_val, comp


def test_sp8_inputs_are_as_committed():
    sp8_row, sp8_val = _sp8()
    assert sp8_val["value"] is None and sp8_val["checks"]["7_steps_fall"] is False
    assert sp8_val["D12"] == pytest.approx(-4.070e-5, abs=1e-8)
    assert max(abs(x) for x in sp8_row["noise_changes_both"]) == pytest.approx(2.48e-5, rel=1e-3)


@pytest.mark.parametrize("delta,want", [(1e-6, "A"), (-4.0e-6, "A"), (3e-5, "B"), (-2.1e-5, "B"), (1e-5, "C"),
                                        (-5e-6, "C")])
def test_reading_on_made_up_rows(delta, want):
    row, sp8_row, sp8_val, comp = _made_up(delta=delta)
    res = s9.apply_rule(row, sp8_row, sp8_val, comp)
    assert all(res["checks"].values()) and len(res["checks"]) == 6, res["checks"]
    assert res["reading"] == want
    assert res["delta"] == row["forms"]["both"]["value"] - sp8_row["forms"]["both"]["value"]
    assert res["R"] == abs(res["delta"]) and res["D12"] == sp8_val["D12"]
    model = max(abs(x) for x in sp8_row["noise_changes_both"])
    assert res["sp8_noise_term"] == model
    assert res["model_scaled"] == pytest.approx(model * 1e-18 / (math.sqrt(2) * 1e-16), rel=1e-15)
    assert res["line_A"] == 0.1 * abs(sp8_val["D12"]) and res["line_B"] == 0.5 * abs(sp8_val["D12"])


def test_classify_lines():
    d12 = -4.07e-5
    assert s9.classify(0.1 * abs(d12), d12) == "A"
    assert s9.classify(0.5 * abs(d12), d12) == "B"
    assert s9.classify(0.3 * abs(d12), d12) == "C"


def _breakers():
    return {
        "1_parts": [lambda r, s, v, c: r.update(N=909), lambda r, s, v, c: r.update(chunk=1500),
                    lambda r, s, v, c: r.pop("noise_ld"), lambda r, s, v, c: r.update(arithmetic="double"),
                    lambda r, s, v, c: r["sp6_parts"].update(of=3),
                    lambda r, s, v, c: (r.update(E="-2.133164190777730619000"), r["sp6_parts"].update(E_parts=r["E"]))],
        "2_norm": [lambda r, s, v, c: r.update(norm_ratio=1 + 2e-6)],
        "3_same_state_and_points": [lambda r, s, v, c: r.update(H_R=r["H_R"] * (1 + 2e-9)),
                                    lambda r, s, v, c: r.update(H_R_prime=r["H_R_prime"] * (1 - 2e-9))],
        "4_c3_c4": [lambda r, s, v, c: r.update(checkC3_rel=2e-3), lambda r, s, v, c: r.update(checkC4_gPq_rel=2e-5)],
        "5_sp8": [lambda r, s, v, c: v.update(value=190.8), lambda r, s, v, c: v["checks"].update({"7_steps_fall": True}),
                  lambda r, s, v, c: v["checks"].update({"2_norm": False}),
                  lambda r, s, v, c: v.update(s_12=v["s_12"] + 1e-12), lambda r, s, v, c: v.update(D12=v["D12"] * 2),
                  lambda r, s, v, c: v.update(rule="SP7")],
        "6_components": [lambda r, s, v, c: c["Af"].update(n=909), lambda r, s, v, c: c["Bf"].update(nonzero=False),
                         lambda r, s, v, c: c.update(mantissa_bits=[53, 64]),
                         lambda r, s, v, c: c.update(arithmetic=["double", "longdouble"])],
    }


@pytest.mark.parametrize("check,breaker", [(c, b) for c, bs in _breakers().items() for b in bs],
                         ids=[f"{c}-{i}" for c, bs in _breakers().items() for i in range(len(bs))])
def test_rule_gives_no_reading_when_a_check_fails(check, breaker):
    args = list(_made_up())
    breaker(*args)
    res = s9.apply_rule(*args)
    assert res["reading"] is None and res["checks"][check] is False, res["checks"]
    assert "R" not in res


def test_missing_inputs_give_no_reading(tmp_path):
    res, lines = s9.reading(rows_dir=tmp_path, write=False)
    assert res["reading"] is None and res["checks"] == {"inputs_present": False}
    row, sp8_row, sp8_val, comp = _made_up()
    assert s9.apply_rule(row, sp8_row, sp8_val, None)["checks"] == {"inputs_present": False}


@pytest.mark.skipif(not HAVE_ROW, reason="SP9's row is not committed yet")
def test_committed_parts_and_row():
    parts = [json.loads(s9.part_file(k).read_text()) for k in range(4)]
    ok, msg = s4.parts_check(parts, 4)
    assert ok and msg == "parts 0..3 of 4 cover chunks 0..2180 once"
    assert all(p["arithmetic"] == "longdouble" and p["longdouble_mantissa_bits"] == 64 and p["threads"] == "1"
               and (p["omega"], p["quadrature_n"], p["chunk"], p["N"]) == (12, 8, 1000, 910) for p in parts)
    row = json.loads(s9.row_file().read_text())
    sp8_row = json.loads(s6.row_file(*s9.SP8_ROW, d=s9.SP8_ROWS).read_text())
    assert row["noise_ld"] is True and row["noise_eps"] == 1e-16 and len(row["noise_changes_both"]) == 3
    assert row["E"] == parts[0]["E"] == sp8_row["E"] and row["N"] == 910


@pytest.mark.skipif(not HAVE_ROW, reason="SP9's row is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s9.reading(write=False)
    stored = json.loads(s9.READING_FILE.read_text())
    assert json.loads(json.dumps(res, default=str)) == stored
    assert s9.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
    assert stored["reading"] in (None, "A", "B", "C")


def test_rows_of_different_size_give_no_reading(two_chunkings):
    """Parts of another basis (here Omega = 2 against SP8's Omega = 12) give no component comparison: check 6 fails."""
    parts_small = two_chunkings[1000][1]
    parts_sp8 = s9.load_parts(s9.SP8_ROW, 4, s9.SP8_PARTS)
    comp = s9.component_rounding(parts_small, parts_sp8)
    assert comp["size_mismatch"] is True and "Af" not in comp
    row, sp8_row, sp8_val, _ = _made_up()
    res = s9.apply_rule(row, sp8_row, sp8_val, comp)
    assert res["reading"] is None and res["checks"]["6_components"] is False
