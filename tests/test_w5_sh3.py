"""Tests of rule SH3 (helium/w5/sh3_shr_double12.py, W5 run 61): rule SH2's Omega = 12 rows of S_HR(2^3S) again in rule
SH1's double-precision code, to measure the rounding of SH2's long-double value row (a measurement, no value).

The row command is run at Omega = 2 on a truncated order-4 rule (monkeypatched, as tests/test_w5_sp11.py does). The
reading and its checks are tested on made-up double rows built from SH2's committed long-double rows (the numbers mean
nothing; the arithmetic and the checks are what is tested). SH2's committed inputs must pass as they stand. SH3's own
rows, once committed, are checked for being the named rows; the reading, once committed, is reproduced."""

import copy
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sh3_shr_double12 as s3  # noqa: E402
import sh1_shr as sh1  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROWS = all(s3.row_file(c).exists() for c in s3.CHUNKS)
HAVE_READING = HAVE_ROWS and (W5 / s3.READING_NAME).exists()


def made_up(deltas=(1e-6, -4e-7)):
    """Double rows made from SH2's committed long-double rows: S_HR transformed shifted by `deltas`, the long-double
    fields dropped, a host record with one thread added."""
    dbl, lng, val, s10, a8, a10 = s3.load_inputs(base=pathlib.Path("/nonexistent"))
    out = {}
    for c, d in zip(s3.CHUNKS, deltas):
        r = copy.deepcopy(lng[c])
        r.pop("arithmetic")
        r.pop("noise_eps", None)
        r["S_HR_transformed"] = f"{float(r['S_HR_transformed']) + d:.12f}"
        r["host"] = {"cpu": "made-up CPU", "omp_num_threads": "1"}
        out[c] = r
    return out, lng, val, s10, a8, a10


def test_rule_constants():
    assert (s3.OMEGA, s3.ORDER, s3.CHUNKS) == (12, 8, (250, 150))
    assert s3.SCALE == 2.0 ** -11 and (s3.A_FRACTION, s3.B_FRACTION, s3.LINEAR_GUARD) == (0.1, 0.5, 1e-6)
    assert s3.row_file(250).name == "omega12_n8_chunk250.json" and s3.row_file(150).parent.name == "sh3_rows"
    assert s3.sh2_row_file(150) == sh2.ROWS_DIR / "omega12_n8_chunk150.json"
    assert sh2.VALUE_ROW == (12, 8, 250) and (12, 8, 150) in sh2.PRODUCTION
    v = json.loads(sh2.VALUE_FILE.read_text())
    assert v["S_HR"] == s3.SH2_STATED["value"]
    assert v["u_parts"]["noise"] == s3.SH2_STATED["noise"] and v["u_parts"]["rounding"] == s3.SH2_STATED["rounding"]
    assert abs(v["steps"]["omega_10_to_12"] - s3.SH2_D12) <= 5e-9
    assert sh1.NOISE_EPS == 1e-12 and sh2.NOISE_EPS == 1e-16


def test_committed_inputs_pass_and_give_reading_a():
    res, lines = s3.apply_rule(*made_up())
    assert res["all_checks_pass"] and res["reading"] == "A", lines
    assert res["D12_from_rows"] == pytest.approx(s3.SH2_D12, abs=5e-9)
    s8 = json.loads((sh1.ROWS_DIR / "omega8_n8_chunk1500.json").read_text())["rows"][0]["S_HR_transformed"]
    s10 = json.loads((sh1.ROWS_DIR / "omega10_n8_chunk1500.json").read_text())["rows"][0]["S_HR_transformed"]
    assert res["D10_sh1_double"] == float(s10) - float(s8)
    assert res["D10_sh1_double"] == pytest.approx(-7.574e-5, abs=5e-9)
    assert res["sh2_rounding_term"] == pytest.approx(3.0e-10, abs=1e-12)


def test_arithmetic_by_hand():
    res, _ = s3.apply_rule(*made_up((2e-6, -5e-6)))
    assert res["delta_double_minus_long"]["250"] == pytest.approx(2e-6, abs=2e-12)
    assert res["delta_double_minus_long"]["150"] == pytest.approx(-5e-6, abs=2e-12)
    assert res["R_scaled"] == pytest.approx(5e-6 / 2048, rel=1e-5)
    assert res["M"] == res["R_scaled"]
    # the long-double regrouping is SH2's (+3.0e-10); the double one is (-5e-6 + 3e-10) - 2e-6
    assert res["double_regrouping"] == pytest.approx(-7e-6 + 3.0e-10, abs=3e-12)
    assert res["noise_model_over_M"] == pytest.approx(max(made_up()[1][250]["noise_changes"]) / res["M"], rel=1e-12)
    # tiny deltas: M is SH2's rounding term
    res, _ = s3.apply_rule(*made_up((1e-10, 0.0)))
    assert res["M"] == pytest.approx(3.0e-10, abs=1e-12) and res["reading"] == "A"


@pytest.mark.parametrize("M,reading", [(7.0e-6, "A"), (7.1e-6, "C"), (3.5e-5, "C"), (3.6e-5, "B"), (1.0, "B")])
def test_classify(M, reading):
    assert s3.classify(M, s3.SH2_D12) == reading
    assert set(s3.READINGS) == {"A", "B", "C"}


def _break(field, value, chunk=250, where="dbl"):
    def f(inputs):
        dbl, lng, val, s10, a8, a10 = inputs
        target = dbl if where == "dbl" else lng
        if value is None:
            target[chunk].pop(field)
        else:
            target[chunk][field] = value
        return dbl, lng, val, s10, a8, a10
    return f


def _break_val(path, value):
    def f(inputs):
        dbl, lng, val, s10, a8, a10 = inputs
        d = val
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
        return dbl, lng, val, s10, a8, a10
    return f


def _break_host(key, value):
    def f(inputs):
        dbl, lng, val, s10, a8, a10 = inputs
        dbl[150]["host"][key] = value
        return dbl, lng, val, s10, a8, a10
    return f


BREAKERS = {
    "1 wrong Omega": (_break("omega", 10), "1_rows"),
    "1 wrong order": (_break("quadrature_n", 10), "1_rows"),
    "1 wrong rule": (_break("rule", "symmetric"), "1_rows"),
    "1 wrong chunk": (_break("chunk", 1500, chunk=150), "1_rows"),
    "1 long-double field": (_break("arithmetic", "longdouble"), "1_rows"),
    "1 other N": (_break("N", 657), "1_rows"),
    "1 other E": (_break("E", "-2.175229378236790649823"), "1_rows"),
    "1 no host": (_break("host", None), "1_rows"),
    "1 two threads": (_break_host("omp_num_threads", "2"), "1_rows"),
    "1 threads unset": (_break_host("omp_num_threads", None), "1_rows"),
    "2 H_R' off": (_break("H_R_prime", "66.368385227954"), "2_row_checks"),
    "2 H_R off": (_break("H_R", "-2.164677956040"), "2_row_checks"),
    "2 psi_g": (_break("psi_g", 2e-6), "2_row_checks"),
    "2 Cauchy-Schwarz": (_break("S_HR_plain", "400.0"), "2_row_checks"),
    "3 Q_f": (_break("Q_f", "16.896213675239"), "3_state_integrals"),
    "3 Q_fprime": (_break("Q_fprime", "-199.581233177466"), "3_state_integrals"),
    "3 Q_g": (_break("Q_g", "16.681770182815"), "3_state_integrals"),
    "3 Q_mean": (_break("Q_mean", "1.815196837627"), "3_state_integrals"),
    "3 H_R' direct": (_break("H_R_prime_direct", "66.368285237953"), "3_state_integrals"),
    "3 norm": (_break("norm_ratio", 0.9999999964537877), "3_state_integrals"),
    "3 psi_g direct": (_break("psi_g_direct", 1.0725e-08), "3_state_integrals"),
    "4 SH2 noise": (_break_val(("u_parts", "noise"), "1.91e-04"), "4_sh2_inputs"),
    "4 SH2 rounding": (_break_val(("u_parts", "rounding"), "3.01e-10"), "4_sh2_inputs"),
    "4 SH2 value": (_break_val(("S_HR",), "203.051122899"), "4_sh2_inputs"),
    "4 SH2 check": (_break_val(("checks", "3_psi_g"), False), "4_sh2_inputs"),
    "4 SH2 all": (_break_val(("all_checks_pass",), False), "4_sh2_inputs"),
    "4 SH2 row": (_break_val(("value_row",), [10, 8, 250]), "4_sh2_inputs"),
    "4 SH2 step": (_break_val(("steps", "omega_10_to_12"), -7.1e-5), "4_sh2_inputs"),
    "4 SH2 rule": (_break_val(("rule",), "SH1"), "4_sh2_inputs"),
    "5 large difference": (_break("S_HR_transformed", "203.051422898149"), "5_small_perturbation"),
}


@pytest.mark.parametrize("name", sorted(BREAKERS))
def test_a_failed_check_gives_no_reading(name):
    breaker, check = BREAKERS[name]
    res, lines = s3.apply_rule(*breaker(made_up()))
    assert res["checks"][check] is False, lines
    assert res["all_checks_pass"] is False and res["reading"] is None and res["reading_text"] is None
    assert "rule SH3 gives no reading: a check failed" in lines


def test_missing_inputs_give_no_reading():
    dbl, lng, val, s10, a8, a10 = made_up()
    dbl[150] = None
    res, lines = s3.apply_rule(dbl, lng, val, s10, a8, a10)
    assert res["reading"] is None and "SH3 chunk 150" in res["reason"]
    dbl, lng, val, s10, a8, a10 = made_up()
    res, _ = s3.apply_rule(dbl, lng, None, s10, a8, a10)
    assert res["reading"] is None and "SH2 value file" in res["reason"]


def test_row_command_refuses_a_rerun_and_other_chunks(tmp_path, monkeypatch):
    f = s3.row_file(250, tmp_path)
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(sh1, "shr_row", lambda *a, **k: pytest.fail("shr_row must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh3", "row", "--chunk", "250", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s3.main()
    assert f.read_text() == "{}\n"
    monkeypatch.setattr(sys, "argv", ["sh3", "row", "--chunk", "1000", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="chunk 250 or 150"):
        s3.main()


def test_reading_command_is_applied_once(tmp_path, monkeypatch):
    (tmp_path / s3.READING_NAME).write_text("{}\n")
    monkeypatch.setattr(s3, "apply_rule", lambda *a, **k: pytest.fail("apply_rule must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh3", "reading", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="applied once"):
        s3.main()


def test_row_command_at_omega_2(tmp_path, monkeypatch):
    r1, r2, r12, w = ep.log_rule(4)
    k = 9000
    monkeypatch.setattr(ep, "log_rule", lambda n: (r1[:k], r2[:k], r12[:k], w[:k]))
    monkeypatch.setattr(s3, "OMEGA", 2)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setattr(sys, "argv", ["sh3", "row", "--chunk", "150", "--outdir", str(tmp_path)])
    s3.main()
    doc = json.loads(s3.row_file(150, tmp_path).read_text())
    row = doc["rows"][0]
    assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (2, 8, 150, "log")
    assert "arithmetic" not in row and row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"]
    assert len(row["noise_changes"]) == sh1.NOISE_DRAWS
    # the same row by SH1's code directly, on the same truncated rule: identical
    ref = sh1.shr_row(2, n=8, chunk=150, rule="log", log=lambda *a: None)
    for key in s3.FORMS + tuple(s3.STATE_TOLERANCES):
        assert row[key] == ref[key], key


@pytest.mark.skipif(not HAVE_ROWS, reason="SH3's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    for c in s3.CHUNKS:
        doc = json.loads(s3.row_file(c).read_text())
        row, ref = doc["rows"][0], json.loads(s3.sh2_row_file(c).read_text())["rows"][0]
        assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (12, 8, c, "log")
        assert "arithmetic" not in row and row["N"] == ref["N"] == 658 and row["E"] == ref["E"]
        assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"] and row["host"]["commit"]


@pytest.mark.skipif(not HAVE_READING, reason="SH3's reading is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s3.apply_rule(*s3.load_inputs())
    committed = json.loads((W5 / s3.READING_NAME).read_text())
    assert json.loads(json.dumps(res)) == committed
    text = (W5 / s3.OUTPUT_NAME).read_text().splitlines()
    assert text[1:] == lines
