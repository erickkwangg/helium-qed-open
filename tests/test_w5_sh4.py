"""Tests of rule SH4 (helium/w5/sh4_shr_ld_chunks12.py, W5 run 61): rule SH2's Omega = 12 row of S_HR(2^3S) at two
more chunk sizes in SH2's long-double code, so that four groupings of its sums measure its rounding (a measurement, no
value).

The row command is run at Omega = 2 on a truncated order-4 rule (monkeypatched, as tests/test_w5_sp11.py does). The
reading and its checks are tested on made-up rows built from SH2's committed rows (the numbers mean nothing). SH2's and
SH3's committed inputs must pass as they stand. SH4's own rows, once committed, are checked for being the named rows;
the reading, once committed, is reproduced."""

import copy
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sh4_shr_ld_chunks12 as s4  # noqa: E402
import sh3_shr_double12 as s3  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROWS = all(s4.row_file(c).exists() for c in s4.CHUNKS)
HAVE_READING = HAVE_ROWS and (W5 / s4.READING_NAME).exists()


def made_up(deltas=(4e-10, -2e-10)):
    """SH4-like rows made from SH2's committed value row: chunk set, S_HR transformed shifted by `deltas`, a host
    record with one thread."""
    new, lng, val, s10, r3 = s4.load_inputs(base=pathlib.Path("/nonexistent"))
    out = {}
    for c, d in zip(s4.CHUNKS, deltas):
        r = copy.deepcopy(lng[250])
        r["chunk"] = c
        r["S_HR_transformed"] = f"{float(r['S_HR_transformed']) + d:.12f}"
        r["host"] = {"cpu": "made-up CPU", "omp_num_threads": "1"}
        out[c] = r
    return out, lng, val, s10, r3


def test_rule_constants():
    assert (s4.OMEGA, s4.ORDER, s4.CHUNKS, s4.SH2_CHUNKS) == (12, 8, (200, 300), (150, 250))
    assert s4.ALL_CHUNKS == (150, 200, 250, 300) and (s4.A_FRACTION, s4.B_FRACTION) == (0.1, 0.5)
    assert s4.row_file(200).name == "omega12_n8_chunk200.json" and s4.row_file(300).parent.name == "sh4_rows"
    assert (12, 8, 150) in sh2.PRODUCTION and sh2.VALUE_ROW == (12, 8, 250) and sh2.NOISE_EPS == 1e-16
    assert s4.FORMS == s3.FORMS
    r3 = json.loads((W5 / s3.READING_NAME).read_text())
    assert tuple(r3["checks"]) == s4.SH3_CHECKS


def test_committed_inputs_pass_and_arithmetic():
    res, lines = s4.apply_rule(*made_up())
    assert res["all_checks_pass"] and res["reading"] == "A", lines
    assert res["S_spread"] == pytest.approx(6e-10, abs=3e-12)      # +4e-10 (200), +3e-10 (150), -2e-10 (300)
    assert res["minus_chunk250"]["150"] == pytest.approx(3.0e-10, abs=2e-12)
    assert res["S_over_D12"] == pytest.approx(res["S_spread"] / 7.037e-5, rel=1e-12)
    assert res["sh3_double_regrouping"] == pytest.approx(-1.016e-2, abs=5e-5)
    assert res["noise_model_over_S"] == pytest.approx(max(made_up()[1][250]["noise_changes"]) / res["S_spread"])


@pytest.mark.parametrize("deltas,reading", [((1e-6, -1e-6), "A"), ((7.0e-6, 0.0), "A"), ((7.2e-6, 0.0), "C"),
                                            ((2e-5, -1.5e-5), "C"), ((2e-5, -1.6e-5), "B"), ((1e-3, 0.0), "B")])
def test_readings(deltas, reading):
    res, lines = s4.apply_rule(*made_up(deltas))
    assert res["all_checks_pass"] and res["reading"] == reading, lines
    assert f"reading: {s4.READINGS[reading]}" in lines


def _set(where, chunk, field, value):
    def f(inputs):
        new, lng, val, s10, r3 = inputs
        target = new if where == "new" else lng
        if value is None:
            target[chunk].pop(field)
        else:
            target[chunk][field] = value
        return new, lng, val, s10, r3
    return f


def _set_doc(which, path, value):
    def f(inputs):
        new, lng, val, s10, r3 = inputs
        d = val if which == "sh2" else r3
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
        return new, lng, val, s10, r3
    return f


def _threads(value):
    def f(inputs):
        new, lng, val, s10, r3 = inputs
        new[300]["host"]["omp_num_threads"] = value
        return new, lng, val, s10, r3
    return f


BREAKERS = {
    "1 wrong Omega": (_set("new", 200, "omega", 10), "1_rows"),
    "1 wrong order": (_set("new", 200, "quadrature_n", 10), "1_rows"),
    "1 wrong chunk": (_set("new", 300, "chunk", 250), "1_rows"),
    "1 double arithmetic": (_set("new", 200, "arithmetic", None), "1_rows"),
    "1 other noise size": (_set("new", 200, "noise_eps", 1e-12), "1_rows"),
    "1 other N": (_set("new", 300, "N", 657), "1_rows"),
    "1 other E": (_set("new", 300, "E", "-2.175229378236790649823"), "1_rows"),
    "1 no host": (_set("new", 200, "host", None), "1_rows"),
    "1 two threads": (_threads("2"), "1_rows"),
    "2 H_R' off": (_set("new", 200, "H_R_prime", "66.368385227954"), "2_row_checks"),
    "2 psi_g": (_set("new", 300, "psi_g", 2e-6), "2_row_checks"),
    "2 Cauchy-Schwarz": (_set("new", 300, "S_HR_plain", "400.0"), "2_row_checks"),
    "3 Q_f": (_set("new", 200, "Q_f", "16.896213665539"), "3_state_integrals"),
    "3 Q_fprime": (_set("new", 300, "Q_fprime", "-199.581233186966"), "3_state_integrals"),
    "3 norm": (_set("new", 200, "norm_ratio", 0.9999999964447877), "3_state_integrals"),
    "3 psi_g direct": (_set("new", 300, "psi_g_direct", 1.07246e-08), "3_state_integrals"),
    "4 SH2 noise": (_set_doc("sh2", ("u_parts", "noise"), "1.91e-04"), "4_sh2_inputs"),
    "4 SH2 step": (_set_doc("sh2", ("steps", "omega_10_to_12"), -7.1e-5), "4_sh2_inputs"),
    "4 SH2 check": (_set_doc("sh2", ("checks", "1_R3_ld_rows"), False), "4_sh2_inputs"),
    "5 SH3 reading": (_set_doc("sh3", ("reading",), "A"), "5_sh3_reading"),
    "5 SH3 check 5": (_set_doc("sh3", ("checks", "5_small_perturbation"), True), "5_sh3_reading"),
    "5 SH3 check 2": (_set_doc("sh3", ("checks", "2_row_checks"), False), "5_sh3_reading"),
    "5 SH3 rule": (_set_doc("sh3", ("rule",), "SH2"), "5_sh3_reading"),
}


@pytest.mark.parametrize("name", sorted(BREAKERS))
def test_a_failed_check_gives_no_reading(name):
    breaker, check = BREAKERS[name]
    res, lines = s4.apply_rule(*breaker(made_up()))
    assert res["checks"][check] is False, lines
    assert res["all_checks_pass"] is False and res["reading"] is None and res["reading_text"] is None
    assert "rule SH4 gives no reading: a check failed" in lines


def test_missing_inputs_give_no_reading():
    new, lng, val, s10, r3 = made_up()
    new[300] = None
    res, _ = s4.apply_rule(new, lng, val, s10, r3)
    assert res["reading"] is None and "SH4 chunk 300" in res["reason"]
    new, lng, val, s10, r3 = made_up()
    res, _ = s4.apply_rule(new, lng, val, s10, None)
    assert res["reading"] is None and "SH3 reading file" in res["reason"]


def test_row_command_refuses_a_rerun_and_other_chunks(tmp_path, monkeypatch):
    f = s4.row_file(200, tmp_path)
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(sh2, "shr_row_ld", lambda *a, **k: pytest.fail("shr_row_ld must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh4", "row", "--chunk", "200", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s4.main()
    assert f.read_text() == "{}\n"
    monkeypatch.setattr(sys, "argv", ["sh4", "row", "--chunk", "250", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="chunk 200 or 300"):
        s4.main()


def test_reading_command_is_applied_once(tmp_path, monkeypatch):
    (tmp_path / s4.OUTPUT_NAME).write_text("x\n")
    monkeypatch.setattr(s4, "apply_rule", lambda *a, **k: pytest.fail("apply_rule must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh4", "reading", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="applied once"):
        s4.main()


def test_row_command_at_omega_2(tmp_path, monkeypatch):
    r1, r2, r12, w = ep.log_rule(4)
    k = 9000
    monkeypatch.setattr(ep, "log_rule", lambda n: (r1[:k], r2[:k], r12[:k], w[:k]))
    monkeypatch.setattr(s4, "OMEGA", 2)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setattr(sys, "argv", ["sh4", "row", "--chunk", "300", "--outdir", str(tmp_path)])
    s4.main()
    row = json.loads(s4.row_file(300, tmp_path).read_text())["rows"][0]
    assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (2, 8, 300, "log")
    assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16
    assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"]
    ref = sh2.shr_row_ld(2, n=8, chunk=300, rule="log", log=lambda *a: None)
    for key in s4.FORMS + tuple(s4.STATE_TOLERANCES):
        assert row[key] == ref[key], key


@pytest.mark.skipif(not HAVE_ROWS, reason="SH4's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    ref = json.loads(s3.sh2_row_file(250).read_text())["rows"][0]
    for c in s4.CHUNKS:
        row = json.loads(s4.row_file(c).read_text())["rows"][0]
        assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (12, 8, c, "log")
        assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16
        assert row["N"] == ref["N"] == 658 and row["E"] == ref["E"]
        assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"] and row["host"]["commit"]


@pytest.mark.skipif(not HAVE_READING, reason="SH4's reading is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s4.apply_rule(*s4.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads((W5 / s4.READING_NAME).read_text())
    assert (W5 / s4.OUTPUT_NAME).read_text().splitlines()[1:] == lines
