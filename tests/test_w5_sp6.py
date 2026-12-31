"""Tests of rule SP6 (helium/w5/sp6_shr_p_ld.py, W5 run 52): S_HR of 2^3P at rule SP5's value row (10, 8, 1500) with
the basis-function sums in long double.

Fast tests use small bases and a truncated quadrature rule (monkeypatched, as tests/test_w5_sp4.py does), so that the
long-double code can be checked against pfree_trial's double code in seconds; the values there mean nothing, the
identities are what is tested. The rule's arithmetic and guards are tested on made-up rows built from SP4's committed
double row. Once SP6's row is committed, its parts, its row and its value are checked too; rebuilding the row from
its parts (a few minutes) is marked slow."""

import copy
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sp6_shr_p_ld as s6  # noqa: E402
import sp4_shr_p as s4  # noqa: E402
import pfree_trial as pf  # noqa: E402
import ea_prime as ep  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402

LD = np.longdouble
ROW = s6.row_file(*s6.VALUE_ROW)
HAVE_ROW = ROW.exists() and s6.VALUE_FILE.exists()


def truncated_rule(n_keep=9000):
    """The first n_keep points of the order-4 log rule (its weights unchanged), as tests/test_w5_sp4.py."""
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


@pytest.fixture(scope="module")
def small_rule():
    return truncated_rule()


@pytest.fixture(scope="module")
def state2():
    return pf.sp1.solve_p(2)


def test_rule_constants():
    assert s6.VALUE_ROW == (10, 8, 1500) and s6.K_PARTS == 4 and s6.NOISE_DRAWS == 3
    assert s6.OMEGA8_ROWS == ((8, 8, 1500), (8, 10, 1500)) and s6.OMEGA8_FACTOR == 3
    assert s6.NOISE_EPS_LD == 1e-16 and pf.NOISE_EPS == 1e-13
    assert np.finfo(LD).nmant + 1 == 64                       # x86-64 extended precision, as the docstring says
    assert s6.EPS_RATIO == float(np.finfo(LD).eps / LD(np.finfo(np.float64).eps)) == 2.0**-11
    assert (s6.TOL_NORM, s6.TOL_H, s6.TOL_C3, s6.TOL_C4, s6.TOL_D2, s6.TOL_ORTHO, s6.TOL_SHARE) == \
        (s4.TOL_NORM, s4.TOL_H, s4.TOL_C3, s4.TOL_C4, s4.TOL_D2_RULE["SP5"], s4.TOL_ORTHO, s4.TOL_SHARE)
    assert len(s6.TARGETS) == 13 and len(set(s6.TARGETS)) == 13


def test_split_and_join_are_exact():
    rng = np.random.default_rng(3)
    v = (rng.standard_normal(200).astype(LD) / LD(3)) * (LD(10) ** rng.integers(-30, 30, 200).astype(LD))
    hi, lo = s6.split_ld(v)
    assert np.all(s6.join_ld(hi, lo) == v)
    assert hi == [float(x) for x in v] and any(x != 0 for x in lo)
    back = json.loads(json.dumps({"hi": hi, "lo": lo}))       # the parts are stored as JSON
    assert np.all(s6.join_ld(back["hi"], back["lo"]) == v)


def test_contraction_equals_the_basis_fields_sums(state2):
    """Random point coefficients of all five kinds: the long-double contraction (contract_coefficients,
    primitive_factors, apply_coefficients) equals the direct double sums with second_order.basis_fields to rounding;
    and u_y from the same primitives equals sum_N y_N Phi_N."""
    st = state2[0]
    rng = np.random.default_rng(11)
    r1, r2, r12, w = ep.log_rule(4)
    idx = rng.choice(r1.size, 300, replace=False)
    a1, a2, a = r1[idx], r2[idx], r12[idx]
    val, g1, g2, l1, l2 = so.basis_fields(st.basis, "P", a1, a2, a)
    p, T = a1.size, 4
    c_val, c_l1, c_l2 = (rng.standard_normal((p, 3, T)) for _ in range(3))
    c_g1, c_g2 = (rng.standard_normal((p, 3, 3, T)) for _ in range(2))
    direct = (np.einsum("pNm,pmt->tN", val, c_val) + np.einsum("pNm,pmt->tN", l1, c_l1)
              + np.einsum("pNm,pmt->tN", l2, c_l2) + np.einsum("pNmi,pmit->tN", g1, c_g1)
              + np.einsum("pNmi,pmit->tN", g2, c_g2))
    v1, v2, vr = qd.frame(a1, a2, a)
    u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
    A, S = s6.contract_coefficients(v1, v2, u1, u2, ur, c_val, c_l1, c_l2, c_g1, c_g2)
    Fd, Fs = s6.primitive_factors(s6.BasisLD(st.basis), a1, a2, a)
    ld = s6.apply_coefficients(Fd, Fs, A, S)
    assert ld.dtype == LD and ld.shape == direct.shape
    for t in range(T):
        assert float(np.max(np.abs(ld[t] - direct[t]))) <= 1e-12 * np.max(np.abs(direct[t]))
    y = rng.standard_normal(len(st.basis))
    uy = v1.astype(LD) * (Fd[0] @ y.astype(LD))[:, None] - v2.astype(LD) * (Fs[0] @ y.astype(LD))[:, None]
    ref = np.einsum("pNm,N->pm", val, y)
    assert float(np.max(np.abs(uy - ref))) <= 1e-12 * np.max(np.abs(ref))


def test_vectors_free_ld_equals_vectors_free(monkeypatch, small_rule, state2):
    """Truncated rule, Omega = 2: the 13 long-double vectors equal pfree_trial.vectors_free's to 1e-13 of each
    vector's largest entry, and every scalar sum is identical (the same lines, in double)."""
    monkeypatch.setattr(ep, "log_rule", lambda n: small_rule)
    st = state2[0]
    y = np.random.default_rng(pf.Y_SEED).standard_normal(len(st.basis))
    d = pf.vectors_free(st, st.energy.mid(), n=4, chunk=1000, y=y)
    ld = s6.vectors_free_ld(st, st.energy.mid(), n=4, chunk=1000, y=y)
    for i in range(4):
        assert ld[i].dtype == LD
        assert float(np.max(np.abs(ld[i] - d[i]))) <= 1e-13 * np.max(np.abs(d[i]))
    for gi in (5, 6):
        assert set(ld[gi]) == set(d[gi])
        for k in d[gi]:
            assert ld[gi][k].dtype == LD
            assert float(np.max(np.abs(ld[gi][k] - d[gi][k]))) <= 1e-13 * np.max(np.abs(d[gi][k])), k
    assert ld[4] == d[4] and ld[7] == d[7]


def test_parts_and_combine_reproduce_the_double_row(monkeypatch, small_rule, tmp_path):
    """Truncated rule, Omega = 1: four parts and `combine` give every form of the double trial row to 1e-10; the row
    records long double and the noise size 1e-16, and its noise changes are at most 1e-2 of the double row's.

    Corrected in run 57: this test also asked for at least 1e-4 of the double row's. Here that is about 1e-25, while
    the change itself (about 1e-24) is below the spacing of doubles at the "both" smooth part (-4.6e-8, spacing
    6.6e-24), so it comes out as 0 or one spacing depending on the last bits of the state's double fields, which go
    through OpenBLAS's CPU-dependent kernels: 0 in all three draws on an AMD EPYC 7763 with OpenBLAS's default kernel
    (the test failed there), one spacing in one draw with OPENBLAS_CORETYPE=Sandybridge or Prescott. Only the upper
    bound holds on every machine."""
    monkeypatch.setattr(ep, "log_rule", lambda n: small_rule)
    om, n, ch, of = 1, 4, 1000, 4
    for k in range(of):
        part = s6.run_part(om, n, ch, k, of)
        assert part["arithmetic"] == "longdouble" and part["longdouble_mantissa_bits"] == 64
        s6.part_file(om, n, ch, k, of, tmp_path).write_text(json.dumps(part) + "\n")
    row = s6.combine(om, n, ch, of=of, parts_dir=tmp_path)
    whole = pf.trial_row(om, n=n, chunk=ch, noise_draws=3)
    assert row["sp6_parts"]["check"] == "parts 0..3 of 4 cover chunks 0..8 once"
    assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and whole["noise_eps"] == 1e-13
    for f in s6.FORMS:
        a, b = row["forms"][f]["value"], whole["forms"][f]["value"]
        assert abs(a - b) <= 1e-10 * max(1.0, abs(b)), (f, a, b)
    for f in s6.OTHER_FORMS:
        assert abs(float(row[f]) - float(whole[f])) <= 1e-10 * max(1.0, abs(float(whole[f])))
    big = max(abs(x) for x in whole["noise_changes_both"])
    small = max(abs(x) for x in row["noise_changes_both"])
    spacing = float(np.spacing(abs(row["forms"]["both"]["smooth"])))
    assert big > 0 and small <= max(1e-2 * big, spacing)


def test_trial_row_default_noise_unchanged(monkeypatch, small_rule):
    """pfree_trial.trial_row's new optional noise size: None (the default) is NOISE_EPS, bit for bit."""
    monkeypatch.setattr(ep, "log_rule", lambda n: small_rule)
    a = pf.trial_row(1, n=4, chunk=1000)
    b = pf.trial_row(1, n=4, chunk=1000, noise_eps=pf.NOISE_EPS)
    for r in (a, b):
        r.pop("seconds"), r.pop("seconds_quadrature")
    assert a == b and a["noise_eps"] == 1e-13


def _sp4_rows():
    return {k: json.loads(s4.row_file(*k).read_text()) for k in (s6.VALUE_ROW,) + s6.OMEGA8_ROWS}


def _sq1():
    return json.loads(s6.SQ1_FILE.read_text())


def _made_up_row(delta=5e-6, noise=(3e-7, -1e-7, 2e-7)):
    """SP4's committed double row with its "both" value moved by delta and made-up noise changes (not real values)."""
    row = copy.deepcopy(_sp4_rows()[s6.VALUE_ROW])
    row["forms"]["both"]["value"] += delta
    row["noise_changes_both"] = list(noise)
    row["arithmetic"] = "longdouble"
    row["sp6_parts"] = {"of": 4, "check": "parts 0..3 of 4 cover chunks 0..1453 once", "E_parts": row["E"],
                        "N_parts": row["N"], "threads": ["1"] * 4, "seconds_parts": [0] * 4}
    return row


def test_rule_arithmetic_on_a_made_up_row():
    rows, sq1 = _sp4_rows(), _sq1()
    row = _made_up_row()
    res = s6.apply_rule(row, rows, sq1)
    assert all(res["checks"].values())
    q = sq1["states"]["2^3P"]
    s_ld = rows[s6.VALUE_ROW]["forms"]["both"]["value"] + 5e-6
    assert res["value"] == s_ld + q["correction"]
    s8 = rows[(8, 8, 1500)]["forms"]["both"]["value"]
    o8 = max(abs(x) for k in s6.OMEGA8_ROWS for x in rows[k]["noise_changes_both"])
    by_hand = 2 * abs(s_ld - s8) + q["u_parts"]["order_term"] + 3e-7 + 3 * o8 + 0.0
    assert abs(res["u"] - by_hand) <= 1e-18
    assert abs(res["rounding_measured"] - 5e-6) < 1e-12
    assert res["u_parts"]["omega8_rounding"] == 3 * o8 and 3.5e-6 < 3 * o8 < 3.6e-6


def _breakers():
    def parts(r, rows, q):
        r["sp6_parts"]["of"] = 5

    def double(r, rows, q):
        r["arithmetic"] = "double"

    def energy(r, rows, q):
        r["sp6_parts"]["E_parts"] = "-2.0"

    def norm(r, rows, q):
        r["norm_ratio"] = 1 + 2e-6

    def rounding(r, rows, q):
        r["forms"]["both"]["value"] += 3e-4

    def h_r(r, rows, q):
        r["H_R"] = r["H_R"] * (1 + 1e-8)

    def c3(r, rows, q):
        r["checkC3_rel"] = 2e-3

    def d2(r, rows, q):
        r["checkD2_dev"] = 2e-4 * r["checkD2_scale"]

    def share(r, rows, q):
        r["noise_changes_both"] = [3.0, 0.0, 0.0]

    def scaled(r, rows, q):
        r["noise_changes_both"] = [1e-12, 0.0, 0.0]

    def sq1_sv(r, rows, q):
        q["states"]["2^3P"]["s_v"] += 1e-9

    def sq1_corr(r, rows, q):
        q["states"]["2^3P"]["correction"] += 1e-12

    def sq1_guards(r, rows, q):
        q["all_guards_pass"] = False

    return {"1_parts": [parts, double, energy], "2_norm": [norm], "3_double_row_reproduced": [rounding, h_r],
            "4_c3_c4": [c3], "5_d2_ortho": [d2], "6_noise_asymmetry": [share], "7_scaled_rounding": [scaled],
            "8_sq1": [sq1_sv, sq1_corr, sq1_guards]}


@pytest.mark.parametrize("check,breaker", [(c, b) for c, bs in _breakers().items() for b in bs],
                         ids=lambda x: x if isinstance(x, str) else x.__name__)
def test_rule_gives_no_value_when_a_check_fails(check, breaker):
    rows, sq1 = _sp4_rows(), _sq1()
    row = _made_up_row()
    breaker(row, rows, sq1)
    res = s6.apply_rule(row, rows, sq1)
    assert res["value"] is None and res["checks"][check] is False


def test_missing_inputs_give_no_value(tmp_path):
    res, lines = s6.value(rows_dir=tmp_path, write=True, value_file=tmp_path / "v.json", output_file=tmp_path / "o.txt")
    assert res["value"] is None and res["checks"] == {"row_present": False}
    res2 = s6.apply_rule(_made_up_row(), {}, _sq1())
    assert res2["value"] is None and res2["checks"] == {"inputs_present": False}


@pytest.mark.skipif(not HAVE_ROW, reason="SP6's row is not committed yet")
def test_committed_parts_and_row():
    row = json.loads(ROW.read_text())
    parts = [json.loads(s6.part_file(*s6.VALUE_ROW, k, s6.K_PARTS).read_text()) for k in range(s6.K_PARTS)]
    ok, msg = s4.parts_check(parts, s6.K_PARTS)
    assert ok and msg == "parts 0..3 of 4 cover chunks 0..1453 once"
    assert all(p["arithmetic"] == "longdouble" and p["threads"] == "1" for p in parts)
    assert row["sp6_parts"]["check"] == msg and row["sp6_parts"]["E_parts"] == row["E"] == parts[0]["E"]
    assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and row["N"] == 572
    assert (row["omega"], row["quadrature_n"], row["chunk"]) == s6.VALUE_ROW


@pytest.mark.skipif(not HAVE_ROW, reason="SP6's row is not committed yet")
def test_committed_value_reproduced():
    stored = json.loads(s6.VALUE_FILE.read_text())
    res, lines = s6.value(write=False)
    assert json.loads(json.dumps(res, default=str)) == stored
    assert (s6.OUTPUT_FILE.read_text()) == "\n".join(lines) + "\n"


@pytest.mark.slow
@pytest.mark.skipif(not HAVE_ROW, reason="SP6's row is not committed yet")
def test_committed_row_rebuilt_from_its_parts():
    """`combine` on the committed parts gives the committed row's forms and noise changes bit for bit (a few minutes:
    the Omega = 10 matrices and the 512-bit solve)."""
    row = json.loads(ROW.read_text())
    again = s6.combine(*s6.VALUE_ROW, of=s6.K_PARTS)
    for f in s6.FORMS:
        assert again["forms"][f] == row["forms"][f]
    assert again["noise_changes_both"] == row["noise_changes_both"]


# ---------------------------------------------------------------------------------------------------- rule SP7
SP7_ROW = s6.row_file(*s6.VALUE_ROW, d=s6.SP7_ROWS_DIR)
HAVE_SP7 = SP7_ROW.exists() and s6.VALUE_FILES["SP7"][0].exists()


def test_sp7_changes_only_the_noise_factor():
    assert s6.NOISE_LD == {"SP6": False, "SP7": True}
    assert s6.VALUE_FILES["SP6"] == (s6.VALUE_FILE, s6.OUTPUT_FILE) and s6.ROWS_DIRS["SP6"] == s6.ROWS_DIR
    rng = np.random.default_rng(5)
    r = rng.standard_normal(1000)
    dbl = 1 + 1e-16 * r                                        # how SP6's factor was formed: rounded to double
    units = (dbl - 1) / 2.0**-53
    assert np.all(units == np.round(units))                    # whole multiples of 1.1e-16: quantized
    assert np.mean(dbl == 1) > 0.5                             # most components not perturbed at all
    ld = 1 + LD(1e-16) * r.astype(LD)                          # SP7's (and SH2's) factor
    assert float(np.max(np.abs((ld - 1) / LD(1e-16) - r.astype(LD)))) < 2e-3


def _sp7_made_up(rows):
    row = _made_up_row()
    row["noise_ld"] = True
    sp6_row = copy.deepcopy(row)
    sp6_row.pop("noise_ld")
    sp6_row["noise_changes_both"] = [1e-9, 0.0, 0.0]
    return row, sp6_row


def test_sp7_check_9():
    rows, sq1 = _sp4_rows(), _sq1()
    row, sp6_row = _sp7_made_up(rows)
    res = s6.apply_rule(row, rows, sq1, rule="SP7", sp6_row=sp6_row)
    assert all(res["checks"].values()) and res["checks"]["9_same_as_sp6"] is True
    assert res["value"] == s6.apply_rule(row, rows, sq1)["value"]
    for change in ("form", "h_r", "no_flag", "no_sp6"):
        r2, p2 = copy.deepcopy(row), copy.deepcopy(sp6_row)
        if change == "form":
            p2["forms"]["ket"]["value"] += 1e-12
        elif change == "h_r":
            p2["H_R"] += 1e-15
        elif change == "no_flag":
            r2.pop("noise_ld")
        else:
            p2 = None
        res2 = s6.apply_rule(r2, rows, sq1, rule="SP7", sp6_row=p2)
        assert res2["value"] is None and res2["checks"]["9_same_as_sp6"] is False, change


@pytest.mark.skipif(not HAVE_SP7, reason="SP7's row is not committed yet")
def test_committed_sp7_row_and_value():
    row = json.loads(SP7_ROW.read_text())
    sp6_row = json.loads(ROW.read_text())
    assert row["noise_ld"] is True and "noise_ld" not in sp6_row and s6.same_as_sp6(row, sp6_row)
    assert row["noise_changes_both"] != sp6_row["noise_changes_both"]
    stored = json.loads(s6.VALUE_FILES["SP7"][0].read_text())
    res, lines = s6.value(write=False, rule="SP7")
    assert json.loads(json.dumps(res, default=str)) == stored
    assert s6.VALUE_FILES["SP7"][1].read_text() == "\n".join(lines) + "\n"
    sp6 = json.loads(s6.VALUE_FILE.read_text())
    assert stored["value"] == sp6["value"] and stored["rule"] == "SP7"
