"""Tests of rule SP8 (helium/w5/sp8_shr_p_omega12.py, W5 run 54): S_HR of 2^3P from SP7's long-double row at the next
basis, Omega = 12, which gives a second basis step.

Fast tests use a small basis and a truncated quadrature rule (monkeypatched, as tests/test_w5_sp6.py does), so that
the second pass can be checked against the row it repeats in seconds; the values there mean nothing, the identities
are what is tested. The rule's arithmetic and checks are tested on made-up rows built from SP7's committed row. Once
SP8's row is committed, its parts, its row, its second pass and its value are checked too."""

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

import sp8_shr_p_omega12 as s8  # noqa: E402
import sp6_shr_p_ld as s6  # noqa: E402
import sp4_shr_p as s4  # noqa: E402
import pfree_trial as pf  # noqa: E402
import ea_prime as ep  # noqa: E402
import sh1_shr as sh  # noqa: E402

HAVE_ROW = s8.row_file().exists() and s8.checks_file().exists() and s8.VALUE_FILE.exists()


def truncated_rule(n_keep=9000):
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


@pytest.fixture(scope="module")
def small_parts(tmp_path_factory):
    """Four parts, the row and the second pass at Omega = 2 on a truncated order-4 rule."""
    mp = pytest.MonkeyPatch()
    rule = truncated_rule()
    mp.setattr(ep, "log_rule", lambda n: rule)
    d = tmp_path_factory.mktemp("sp8")
    om, n, ch, of = 2, 4, 1000, 4
    for k in range(of):
        s6.part_file(om, n, ch, k, of, d).write_text(json.dumps(s6.run_part(om, n, ch, k, of)) + "\n")
    row = s6.combine(om, n, ch, of, parts_dir=d, noise_ld=True)
    chk = s8.run_checks(om, n, ch, of, parts_dir=d)
    mp.undo()
    return row, chk


def test_rule_constants():
    assert s8.ROW == (12, 8, 1500) and s8.N_ROW == 910 and s8.K_PARTS == 4
    assert s8.SP7_ROW == (10, 8, 1500) and s8.OMEGA8_ROWS == ((8, 8, 1500), (8, 10, 1500))
    assert (s8.OMEGA8_FACTOR, s8.SP7_FACTOR) == (2, 1)
    assert (s8.TOL_NORM, s8.TOL_C3, s8.TOL_C4, s8.TOL_D2, s8.TOL_SHARE) == \
        (s6.TOL_NORM, s6.TOL_C3, s6.TOL_C4, s6.TOL_D2, s6.TOL_SHARE) == (1e-6, 1e-3, 1e-5, 1e-4, 1e-2)
    assert s8.TOL_REPRO == 1e-12 and s8.TOL_ORTHO_TERM == 1e-6
    assert s6.NOISE_EPS_LD == 1e-16 and s6.NOISE_DRAWS == 3


def test_second_pass_repeats_the_row(small_parts):
    """The second pass gives the row's "both" smooth part, <H_R> and <H_R'> (the same columns, the same solve), and
    check D2 in exact form is far smaller than the row's (g_y formed in double)."""
    row, chk = small_parts
    assert abs(chk["both_smooth"] - row["forms"]["both"]["smooth"]) <= 1e-12 * abs(row["forms"]["both"]["smooth"])
    assert abs(chk["H_R"] - row["H_R"]) <= 1e-12 * abs(row["H_R"])
    assert abs(chk["H_R_prime"] - row["H_R_prime"]) <= 1e-12 * abs(row["H_R_prime"])
    assert abs(chk["plain"] - float(row["S_HR_plain"])) <= 1e-12 + 1e-9 * abs(chk["plain"])
    assert abs(chk["checkD2_exact_dev"]) <= 1e-14 * chk["checkD2_exact_scale"]
    assert abs(chk["checkD2_exact_scale"] - row["checkD2_scale"]) <= 1e-9 * row["checkD2_scale"]
    assert chk["N"] == row["N"] and chk["E"] == row["E"] and chk["mantissa_bits"] == [64]
    assert chk["columns"] == list(s8.PASS_COLS) and set(chk["alphas"]) == set(s8.PASS_COLS)
    a, m = chk["alphas"], chk["means"]
    assert chk["ortho_term"] == 0.5 * (abs(a["Af"]) * abs(m["Bf"]) + abs(a["Bf"]) * abs(m["Af"]))
    assert max(abs(v) for v in a.values()) <= 10 * row["ortho_check"] + 1e-30
    assert m["b"] == row["H_R"] and m["bp"] == row["H_R_prime"]


def test_gram_columns_is_sh1_gram():
    """gram_columns has sh1_shr.gram's G and means, and its largest |a_j| is gram's ortho."""
    st, S, H = pf.sp1.solve_p(1)
    rng = np.random.default_rng(5)
    cols = [rng.standard_normal(len(st.basis)) for _ in range(3)]
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols)
    G2, means2, alphas = s8.gram_columns(S, H, st.x, st.energy, cols)
    assert G == G2 and means == means2 and ortho == max(abs(v) for v in alphas)


def test_committed_omega10_check_of_the_second_pass():
    """The check run before the rule was pushed (sp8_pass_omega10.json, SP6's committed parts at Omega = 10): it
    repeats SP7's row exactly, its exact D2 is at rounding level, and the row's orthogonality figure is that of
    D2's column bp - kappa g_y, not of the value's columns."""
    chk = json.loads(s8.PASS10_FILE.read_text())
    row = json.loads(s6.row_file(*s8.SP7_ROW, d=s8.SP7_ROWS).read_text())
    assert (chk["omega"], chk["quadrature_n"], chk["chunk"], chk["N"]) == (10, 8, 1500, 572) and chk["E"] == row["E"]
    assert chk["both_smooth"] == row["forms"]["both"]["smooth"]
    assert chk["H_R"] == row["H_R"] and chk["H_R_prime"] == row["H_R_prime"]
    assert abs(chk["checkD2_exact_dev"]) <= 1e-15 * chk["checkD2_exact_scale"]
    assert abs(row["checkD2_dev"]) > 1e-6 * row["checkD2_scale"]
    a = chk["alphas"]
    assert max(abs(a["Af"]), abs(a["Bf"])) < 1e-20 and chk["ortho_term"] < 1e-20
    assert abs(a["bp - kappa g_y"]) == pytest.approx(row["ortho_check"], rel=1e-8)


def _inputs():
    sp7 = json.loads(s8.SP7_FILE.read_text())
    sp7_row = json.loads(s6.row_file(*s8.SP7_ROW, d=s8.SP7_ROWS).read_text())
    sp4_rows = {k: json.loads(s4.row_file(*k).read_text()) for k in s8.OMEGA8_ROWS + (s8.SP7_ROW,)}
    sq1 = json.loads(s8.SQ1_FILE.read_text())
    return sp7, sp7_row, sp4_rows, sq1


def _made_up(step=5e-6, noise=(3e-8, -1e-8, 2e-8), alpha=(1e-12, -2e-12)):
    """SP7's committed row relabelled as an Omega = 12 row with its "both" value moved by step, made-up noise
    changes and a lower energy, and a made-up second pass that repeats it (not real values)."""
    sp7, sp7_row, sp4_rows, sq1 = _inputs()
    row = copy.deepcopy(sp7_row)
    row.update({"omega": 12, "N": 910, "E": "-2.133164190777730619044"})
    row["forms"]["both"]["value"] += step
    row["noise_changes_both"] = list(noise)
    row["sp6_parts"] = {"of": 4, "check": "parts 0..3 of 4 cover chunks 0..1453 once", "E_parts": row["E"],
                        "N_parts": 910, "threads": ["1"] * 4, "seconds_parts": [0] * 4}
    m = {"Af": 3.0, "Bf": -20.0, "b": row["H_R"], "bp": row["H_R_prime"], "b - g_y": 1.0, "bp - kappa g_y": 1.0}
    a = dict(zip(s8.PASS_COLS, (alpha[0], alpha[1], 0.0, 0.0, 1e-9, 1e-9)))
    chk = {"N": 910, "E": row["E"], "E_parts": row["E"], "N_parts": 910, "omega": 12, "quadrature_n": 8,
           "chunk": 1500, "parts_check": "parts 0..3 of 4 cover chunks 0..1453 once", "mantissa_bits": [64],
           "both_smooth": row["forms"]["both"]["smooth"], "H_R": row["H_R"], "H_R_prime": row["H_R_prime"],
           "means": m, "alphas": a, "checkD2_exact_dev": 1e-3, "checkD2_exact_scale": 1e12,
           "ortho_term": 0.5 * (abs(a["Af"]) * abs(m["Bf"]) + abs(a["Bf"]) * abs(m["Af"]))}
    return row, chk, sp7, sp7_row, sp4_rows, sq1


def test_rule_arithmetic_on_a_made_up_row():
    row, chk, sp7, sp7_row, sp4_rows, sq1 = _made_up()
    res = s8.apply_rule(row, chk, sp7, sp7_row, sp4_rows, sq1)
    assert all(res["checks"].values()) and len(res["checks"]) == 9, res["checks"]
    s12, s10 = row["forms"]["both"]["value"], sp7_row["forms"]["both"]["value"]
    s8_ = sp4_rows[(8, 8, 1500)]["forms"]["both"]["value"]
    assert s10 == sp7["s_LD"] and res["s_10"] == s10 and res["s_8"] == s8_
    q = sq1["states"]["2^3P"]
    assert res["value"] == s12 + q["correction"]
    d10, d12 = s10 - s8_, s12 - s10
    r = abs(d12) / abs(d10)
    assert res["D10"] == d10 and res["D12"] == d12 and res["r"] == r and r < 2 / 3
    om8 = max(abs(x) for k in s8.OMEGA8_ROWS for x in sp4_rows[k]["noise_changes_both"])
    want = {"omega_term": 2 * abs(d12), "order_term_sq1": q["u_parts"]["order_term"], "noise_ld": 3e-8,
            "sp7_rounding": sp7["u_parts"]["noise_ld"], "omega8_rounding": 2 * om8,
            "ortho_term": 0.5 * (1e-12 * 20.0 + 2e-12 * 3.0), "half_asymmetry": 0.0}
    assert res["u_parts"] == pytest.approx(want, rel=1e-15, abs=0)
    assert res["u"] == pytest.approx(sum(want.values()), rel=1e-15)
    assert 2.36e-6 < 2 * om8 < 2.38e-6                         # SP4's model at 1e-13, 1.18e-6 per Omega = 8 row


def test_geometric_tail_sets_the_omega_term_when_the_steps_fall_slowly():
    sp7_row, sp4_rows = _inputs()[1], _inputs()[2]
    d10 = sp7_row["forms"]["both"]["value"] - sp4_rows[(8, 8, 1500)]["forms"]["both"]["value"]
    row, chk, sp7, sp7_row, sp4_rows, sq1 = _made_up(step=0.8 * d10)
    res = s8.apply_rule(row, chk, sp7, sp7_row, sp4_rows, sq1)
    assert res["value"] is not None and res["r"] == pytest.approx(0.8, rel=1e-6)
    assert res["u_parts"]["omega_term"] == pytest.approx(abs(res["D12"]) * 4, rel=1e-6)
    assert res["u_parts"]["omega_term"] > 2 * abs(res["D12"])


def _breakers():
    def b(f):
        return f
    return {
        "1_parts": [b(lambda r, c, *_: r.update(N=909)), b(lambda r, c, *_: r.pop("noise_ld")),
                    b(lambda r, c, *_: c.update(mantissa_bits=[53])), b(lambda r, c, *_: c.update(E="-2.1")),
                    b(lambda r, c, *_: r["sp6_parts"].update(of=3)), b(lambda r, c, *_: r.update(arithmetic="double"))],
        "2_norm": [b(lambda r, c, *_: r.update(norm_ratio=1 + 2e-6))],
        "3_second_pass_and_energy": [b(lambda r, c, *_: c.update(both_smooth=c["both_smooth"] * (1 + 1e-11))),
                                     b(lambda r, c, *_: c.update(H_R=c["H_R"] * (1 + 1e-11))),
                                     b(lambda r, c, *_: (r.update(E="-2.133164190760000000000"),
                                                         r["sp6_parts"].update(E_parts=r["E"]),
                                                         c.update(E=r["E"], E_parts=r["E"])))],
        "4_c3_c4": [b(lambda r, c, *_: r.update(checkC3_rel=2e-3)), b(lambda r, c, *_: r.update(checkC4_lap_rel=-2e-5))],
        "5_d2_exact_ortho": [b(lambda r, c, *_: c.update(checkD2_exact_dev=-2e8)),
                             b(lambda r, c, *_: c.update(ortho_term=2e-6))],
        "6_noise_asymmetry": [b(lambda r, c, *_: r.update(noise_changes_both=[3.0, 0.0, 0.0]))],
        "7_steps_fall": [b(lambda r, c, *_: r["forms"]["both"].update(value=r["forms"]["both"]["value"] + 3e-5))],
        "8_sq1": [b(lambda r, c, s7, s7r, s4r, q: q.update(all_guards_pass=False))],
        "9_sp7": [b(lambda r, c, s7, s7r, s4r, q: s7.update(value=None)),
                  b(lambda r, c, s7, s7r, s4r, q: s7["checks"].update({"7_scaled_rounding": False})),
                  b(lambda r, c, s7, s7r, s4r, q: s7.update(s_LD=s7["s_LD"] + 1e-12))],
    }


@pytest.mark.parametrize("check,breaker", [(c, b) for c, bs in _breakers().items() for b in bs],
                         ids=[f"{c}-{i}" for c, bs in _breakers().items() for i in range(len(bs))])
def test_rule_gives_no_value_when_a_check_fails(check, breaker):
    args = list(_made_up())
    breaker(*args)
    res = s8.apply_rule(*args)
    assert res["value"] is None and res["checks"][check] is False, res["checks"]
    assert "u" not in res


def test_missing_inputs_give_no_value(tmp_path):
    res, lines = s8.value(rows_dir=tmp_path, write=False)
    assert res["value"] is None and res["checks"] == {"row_present": False}
    row, chk, sp7, sp7_row, sp4_rows, sq1 = _made_up()
    assert s8.apply_rule(row, chk, None, sp7_row, sp4_rows, sq1)["checks"] == {"inputs_present": False}


@pytest.mark.skipif(not HAVE_ROW, reason="SP8's row is not committed yet")
def test_committed_parts_row_and_second_pass():
    parts = [json.loads(s8.part_file(k).read_text()) for k in range(4)]
    ok, msg = s4.parts_check(parts, 4)
    assert ok and msg == "parts 0..3 of 4 cover chunks 0..1453 once"
    assert all(p["arithmetic"] == "longdouble" and p["longdouble_mantissa_bits"] == 64 and p["threads"] == "1"
               and (p["omega"], p["quadrature_n"], p["chunk"], p["N"]) == (12, 8, 1500, 910) for p in parts)
    row = json.loads(s8.row_file().read_text())
    chk = json.loads(s8.checks_file().read_text())
    assert row["noise_ld"] is True and row["noise_eps"] == 1e-16 and len(row["noise_changes_both"]) == 3
    assert row["E"] == chk["E"] == parts[0]["E"] and row["N"] == chk["N"] == 910


@pytest.mark.skipif(not HAVE_ROW, reason="SP8's row is not committed yet")
def test_committed_value_reproduced():
    res, lines = s8.value(write=False)
    stored = json.loads(s8.VALUE_FILE.read_text())
    assert json.loads(json.dumps(res, default=str)) == stored
    assert s8.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
    if stored["value"] is not None:
        assert math.isfinite(stored["u"]) and stored["u"] == pytest.approx(sum(stored["u_parts"].values()), rel=1e-15)
