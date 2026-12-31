"""Tests of rule SH5 (helium/w5/sh5_shr_ld_omega14.py, W5 run 62): rule SH2's long-double row of S_HR(2^3S) at
Omega = 14, (14, 8, 250) and (14, 8, 150), a third basis step and its regrouping (a measurement, no value).

The row command is run at Omega = 2 on a truncated order-4 rule (monkeypatched, as tests/test_w5_sh4.py does). The
reading and its checks are tested on made-up rows built from SH2's committed value row (the numbers mean nothing).
SH2's and SQ1's committed inputs must pass as they stand. SH5's own rows, once committed, are checked for being the
named rows; the reading, once committed, is reproduced."""

import copy
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sh5_shr_ld_omega14 as s5  # noqa: E402
import sh3_shr_double12 as s3  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import sh1_shr as sh1  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROWS = all(s5.row_file(c).exists() for c in s5.CHUNKS)
HAVE_READING = HAVE_ROWS and (W5 / s5.READING_NAME).exists()
E14 = "-2.175229378236799999999"          # made up: below SH2's Omega = 12 energy


def made_up(d14=-6.5e-5, reg=3e-9):
    """SH5-like rows made from SH2's committed value row: Omega 14, N 988, a lower E, S_HR transformed shifted by d14
    (and by d14 + reg at chunk 150), the plain diagonal sums lowered, a host record with one thread."""
    new, ref, val, s10, sq1 = s5.load_inputs(base=pathlib.Path("/nonexistent"))
    out = {}
    for c in s5.CHUNKS:
        r = copy.deepcopy(ref)
        r.update(omega=14, N=988, chunk=c, E=E14)
        r["S_HR_transformed"] = f"{float(ref['S_HR_transformed']) + d14 + (reg if c == 150 else 0.0):.12f}"
        r["EA_prime_plain"] = f"{float(ref['EA_prime_plain']) - 1e-5:.12f}"
        r["plain_primeprime"] = f"{float(ref['plain_primeprime']) - 1e-5:.12f}"
        r["host"] = {"cpu": "made-up CPU", "omp_num_threads": "1"}
        out[c] = r
    return out, ref, val, s10, sq1


def test_rule_constants():
    assert (s5.OMEGA, s5.ORDER, s5.CHUNKS, s5.VALUE_CHUNK, s5.N_EXPECTED) == (14, 8, (250, 150), 250, 988)
    assert (s5.R_FRACTION, s5.F_RATIO) == (0.5, 2.0 / 3.0)
    assert s5.row_file(250).name == "omega14_n8_chunk250.json" and s5.row_file(150).parent.name == "sh5_rows"
    assert sh2.VALUE_ROW == (12, 8, 250) and sh2.NOISE_EPS == 1e-16 and s5.FORMS == s3.FORMS
    assert s5.STATE_TOLERANCES == __import__("sh4_shr_ld_chunks12").STATE_TOLERANCES
    assert 14 in sh1.h3_q1()
    sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
    from states import STATE_SETUPS, build_basis
    setup = STATE_SETUPS["2^3S"]
    assert len(build_basis(setup["sym"], setup["sets"], 14)) == 988
    assert len(build_basis(setup["sym"], setup["sets"], 12)) == 658


def test_committed_inputs_pass_and_arithmetic():
    rows, ref, val, s10, sq1 = made_up()
    res, lines = s5.apply_rule(rows, ref, val, s10, sq1)
    assert res["all_checks_pass"] and res["reading"] == "N", lines
    assert res["D12"] == pytest.approx(-7.037168799683968e-05, abs=1e-15)
    assert res["D14"] == pytest.approx(-6.5e-5, abs=2e-12)
    assert res["r"] == pytest.approx(6.5e-5 / 7.037168799683968e-05, rel=1e-7)
    assert res["R14"] == pytest.approx(3e-9, abs=2e-12)
    info = res["information_not_a_value"]
    assert info["SQ1_correction"] == pytest.approx(8.301985999992212e-05, rel=1e-15)
    assert info["s14_plus_SQ1_correction"] == pytest.approx(203.051122898149 - 6.5e-5 + 8.301985999992212e-05, abs=2e-12)
    assert info["minus_SQ1_S_HR"] == pytest.approx(-6.5e-5, abs=2e-12)
    assert res["noise_model_omega14"] == max(ref["noise_changes"])
    assert res["forms"]["EA_prime_plain"]["step_12_to_14"] == pytest.approx(-1e-5, abs=1e-12)
    assert "No value, u, total or table changes (rule SH5's use clause)." in lines


@pytest.mark.parametrize("d14,reg,reading", [
    (-6.5e-5, 3e-9, "N"), (-8e-5, 1e-6, "N"), (-4.70e-5, 1e-9, "N"), (-4.68e-5, 1e-9, "F"), (-3e-5, 3e-9, "F"),
    (-1e-6, 1e-9, "F"), (2e-5, 1e-9, "O"), (1e-7, 1e-9, "O"), (-6.5e-5, 3.2e-5, "N"), (-6.5e-5, 3.3e-5, "R"),
    (-6.5e-5, -4e-5, "R"), (-1e-6, 6e-7, "R")])
def test_readings(d14, reg, reading):
    res, lines = s5.apply_rule(*made_up(d14, reg))
    assert res["all_checks_pass"] and res["reading"] == reading, lines
    assert f"reading: {s5.READINGS[reading]}" in lines


def test_all_four_readings_reachable_and_boundary():
    assert {s5.classify(d, -7e-5, r) for d, r in ((-7e-5, 1e-9), (-3e-5, 1e-9), (1e-5, 1e-9), (-7e-5, 4e-5))} == \
        set(s5.READINGS) == {"R", "F", "N", "O"}
    assert s5.classify(-2.0, -3.0, 0.0) == "F"                     # r = 2/3 exactly is (F)
    assert s5.classify(-2.0001, -3.0, 0.0) == "N"
    assert s5.classify(-1.0, -3.0, 0.5) == "R"                     # R14 = |D14|/2 is (R)
    assert s5.classify(-1.0, -3.0, 0.4999) == "F"
    assert s5.classify(0.0, -3.0, 0.0) == "R"                      # a zero step cannot be told from rounding


def _set(chunk, field, value):
    def f(inputs):
        new, ref, val, s10, sq1 = inputs
        if value is None:
            new[chunk].pop(field)
        else:
            new[chunk][field] = value
        return new, ref, val, s10, sq1
    return f


def _set_doc(path, value):
    def f(inputs):
        new, ref, val, s10, sq1 = inputs
        d = val
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
        return new, ref, val, s10, sq1
    return f


def _threads(value):
    def f(inputs):
        new, ref, val, s10, sq1 = inputs
        new[150]["host"]["omp_num_threads"] = value
        return new, ref, val, s10, sq1
    return f


def _both(field, value):
    def f(inputs):
        new, ref, val, s10, sq1 = inputs
        for c in s5.CHUNKS:
            new[c][field] = value
        return new, ref, val, s10, sq1
    return f


BREAKERS = {
    "1 wrong Omega": (_set(250, "omega", 12), "1_rows"),
    "1 wrong order": (_set(250, "quadrature_n", 10), "1_rows"),
    "1 wrong rule": (_set(150, "rule", "symmetric"), "1_rows"),
    "1 wrong chunk": (_set(150, "chunk", 250), "1_rows"),
    "1 double arithmetic": (_set(250, "arithmetic", None), "1_rows"),
    "1 other noise size": (_set(150, "noise_eps", 1e-12), "1_rows"),
    "1 other N": (_set(150, "N", 987), "1_rows"),
    "1 energies differ": (_set(150, "E", "-2.175229378236799999998"), "1_rows"),
    "1 no host": (_set(250, "host", None), "1_rows"),
    "1 two threads": (_threads("2"), "1_rows"),
    "2 H_R' off": (_set(250, "H_R_prime", "66.368385227954"), "2_row_checks"),
    "2 H_R off": (_both("H_R", "-15.0"), "2_row_checks"),
    "2 psi_g": (_both("psi_g", 2e-6), "2_row_checks"),
    "2 Cauchy-Schwarz plain": (_set(150, "S_HR_plain", "400.0"), "2_row_checks"),
    "2 Cauchy-Schwarz transformed": (_set(250, "T_primeprime_transformed", "-1.0"), "2_row_checks"),
    "3 Q_f": (_set(150, "Q_f", "16.896213665539"), "3_state_integrals"),
    "3 H_R": (_set(150, "H_R", "-2.164477956540"), "3_state_integrals"),
    "3 norm": (_set(250, "norm_ratio", 0.9999999964447877), "3_state_integrals"),
    "3 psi_g direct": (_set(150, "psi_g_direct", 1.07246e-08), "3_state_integrals"),
    "4 SH2 noise": (_set_doc(("u_parts", "noise"), "1.91e-04"), "4_sh2_inputs"),
    "4 SH2 step": (_set_doc(("steps", "omega_10_to_12"), -7.1e-5), "4_sh2_inputs"),
    "4 SH2 check": (_set_doc(("checks", "1_R3_ld_rows"), False), "4_sh2_inputs"),
    "4 SH2 rule": (_set_doc(("rule",), "SH1"), "4_sh2_inputs"),
    "4 SH2 value row": (_set_doc(("value_row",), [12, 8, 150]), "4_sh2_inputs"),
    "5 plain E'_A rises": (_set(250, "EA_prime_plain", "-16.0"), "5_plain_falls"),
    "5 plain primeprime rises": (_set(250, "plain_primeprime", "-2583.0"), "5_plain_falls"),
    "6 energy does not fall": (_both("E", "-2.175229378236790649824"), "6_energy_falls"),
    "6 energy rises": (_both("E", "-2.175229378236790000000"), "6_energy_falls"),
    "6 energy not a number": (_both("E", "nan?"), "6_energy_falls"),
}


@pytest.mark.parametrize("name", sorted(BREAKERS))
def test_a_failed_check_gives_no_reading(name):
    breaker, check = BREAKERS[name]
    res, lines = s5.apply_rule(*breaker(made_up()))
    assert res["checks"][check] is False, lines
    assert res["all_checks_pass"] is False and res["reading"] is None and res["reading_text"] is None
    assert "rule SH5 gives no reading: a check failed" in lines


def test_missing_inputs_give_no_reading():
    new, ref, val, s10, sq1 = made_up()
    new[150] = None
    res, _ = s5.apply_rule(new, ref, val, s10, sq1)
    assert res["reading"] is None and "SH5 chunk 150" in res["reason"]
    new, ref, val, s10, sq1 = made_up()
    res, _ = s5.apply_rule(new, ref, val, s10, None)
    assert res["reading"] is None and "SQ1 value file" in res["reason"]
    new, ref, val, s10, sq1 = made_up()
    res, _ = s5.apply_rule(new, None, val, s10, sq1)
    assert res["reading"] is None and "SH2 (12, 8, 250)" in res["reason"]


def test_information_line_needs_sq1s_2s_entry():
    new, ref, val, s10, sq1 = made_up()
    sq1 = copy.deepcopy(sq1)
    sq1["states"]["2^3S"]["value_rule"] = "SP5"
    res, lines = s5.apply_rule(new, ref, val, s10, sq1)
    assert res["all_checks_pass"] and res["information_not_a_value"] is None
    assert not any(x.startswith("information, not a value") for x in lines)


def test_row_command_refuses_a_rerun_and_other_chunks(tmp_path, monkeypatch):
    f = s5.row_file(250, tmp_path)
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(sh2, "shr_row_ld", lambda *a, **k: pytest.fail("shr_row_ld must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh5", "row", "--chunk", "250", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s5.main()
    assert f.read_text() == "{}\n"
    monkeypatch.setattr(sys, "argv", ["sh5", "row", "--chunk", "200", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="chunk 250 or 150"):
        s5.main()


def test_reading_command_is_applied_once(tmp_path, monkeypatch):
    (tmp_path / s5.READING_NAME).write_text("{}\n")
    monkeypatch.setattr(s5, "apply_rule", lambda *a, **k: pytest.fail("apply_rule must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh5", "reading", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="applied once"):
        s5.main()


def test_row_command_at_omega_2(tmp_path, monkeypatch):
    r1, r2, r12, w = ep.log_rule(4)
    k = 9000
    monkeypatch.setattr(ep, "log_rule", lambda n: (r1[:k], r2[:k], r12[:k], w[:k]))
    monkeypatch.setattr(s5, "OMEGA", 2)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setattr(sys, "argv", ["sh5", "row", "--chunk", "150", "--outdir", str(tmp_path)])
    s5.main()
    row = json.loads(s5.row_file(150, tmp_path).read_text())["rows"][0]
    assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (2, 8, 150, "log")
    assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16
    assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"]
    ref = sh2.shr_row_ld(2, n=8, chunk=150, rule="log", log=lambda *a: None)
    for key in s5.FORMS + tuple(s5.STATE_TOLERANCES):
        assert row[key] == ref[key], key


@pytest.mark.skipif(not HAVE_ROWS, reason="SH5's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    ref = json.loads(s3.sh2_row_file(250).read_text())["rows"][0]
    rows = [json.loads(s5.row_file(c).read_text())["rows"][0] for c in s5.CHUNKS]
    for c, row in zip(s5.CHUNKS, rows):
        assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (14, 8, c, "log")
        assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and row["N"] == 988
        assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"] and row["host"]["commit"]
    assert rows[0]["E"] == rows[1]["E"] and float(rows[0]["E"]) < float(ref["E"])


@pytest.mark.skipif(not HAVE_READING, reason="SH5's reading is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s5.apply_rule(*s5.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads((W5 / s5.READING_NAME).read_text())
    assert (W5 / s5.OUTPUT_NAME).read_text().splitlines()[1:] == lines
