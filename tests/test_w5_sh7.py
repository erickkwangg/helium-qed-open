"""Tests of rule SH7 (helium/w5/sh7_shr_ld_comp16.py, W5 run 63): rule SH6's compensated long-double row of
S_HR(2^3S) at Omega = 16, a fourth basis step and its regrouping (a measurement, no value).

The reading and its checks are tested on made-up rows built from SH6's committed Omega = 14 rows (the numbers mean
nothing). SH6's and SH2's committed inputs must pass as they stand. The row command is run at Omega = 2 on a
truncated quadrature. SH7's own rows, once committed, are checked for being the named rows; the reading, once
committed, is reproduced."""

import copy
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sh7_shr_ld_comp16 as s7  # noqa: E402
import sh6_shr_ld_comp14 as s6  # noqa: E402
import sh5_shr_ld_omega14 as s5  # noqa: E402
import sh1_shr as sh1  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROWS = all(s7.row_file(c).exists() for c in s7.CHUNKS)
HAVE_READING = HAVE_ROWS and (W5 / s7.READING_NAME).exists()
Q1 = sh1.h3_q1()


def made_up(d16=-3e-5, reg=3e-9):
    """SH7-like rows made from SH6's committed Omega = 14 rows: Omega 16, N 1413, an energy just below SH6's,
    <H_R'> scaled to H3's Q1 at Omega = 16, plain diagonal sums lowered, S_HR transformed = SH6's chunk-250 value
    + d16 (+ reg at chunk 150), a host record with one thread."""
    new, old, sh6_read, ref = s7.load_inputs(base=pathlib.Path("/nonexistent"))
    out = {}
    for c in s7.CHUNKS:
        r = copy.deepcopy(old[c])
        r["omega"], r["N"] = 16, 1413
        r["E"] = "-2.175229378236791261730"
        r["H_R_prime"] = f"{float(old[c]['H_R_prime']) * Q1[16] / Q1[14]:.12f}"
        r["EA_prime_plain"] = f"{float(old[c]['EA_prime_plain']) - 0.1:.12f}"
        r["plain_primeprime"] = f"{float(old[c]['plain_primeprime']) - 5.0:.12f}"
        base = float(old[s7.VALUE_CHUNK]["S_HR_transformed"])
        r["S_HR_transformed"] = f"{base + d16 + (reg if c == 150 else 0.0):.12f}"
        r["noise_changes"] = [x * 1e4 for x in old[c]["noise_changes"]]
        r["host"] = {"cpu": "made-up CPU", "omp_num_threads": "1"}
        r["peak_rss_kB"] = 1
        out[c] = r
    return out, old, sh6_read, ref


def test_rule_constants():
    assert (s7.OMEGA, s7.ORDER, s7.N_EXPECTED, s7.CHUNKS, s7.VALUE_CHUNK) == (16, 8, 1413, (250, 150), 250)
    assert s7.SUMMATION == s6.SUMMATION == "pairwise within chunks, Neumaier across chunks"
    assert s7.row_file(250).name == "omega16_n8_chunk250.json" and s7.row_file(150).parent.name == "sh7_rows"
    assert set(s7.READINGS) == set(s6.READINGS) == {"R", "F", "N", "O"}
    assert s7.STATE_TOLERANCES == s5.STATE_TOLERANCES and s7.FORMS == s5.FORMS
    assert 16 in Q1


def test_basis_size_at_omega_16():
    sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
    from states import STATE_SETUPS, build_basis
    setup = STATE_SETUPS["2^3S"]
    assert len(build_basis(setup["sym"], setup["sets"], 16)) == s7.N_EXPECTED


def test_committed_inputs_pass_check_4():
    new, old, sh6_read, ref = made_up()
    res, lines = s7.apply_rule(new, old, sh6_read, ref)
    assert res["checks"]["4_sh6_reading"] is True, lines
    assert res["D14c"] == pytest.approx(s7.SH6_D14C, abs=5e-9)
    assert res["R14c"] == pytest.approx(2.522e-7, rel=1e-3)


@pytest.mark.parametrize("d16,reg,reading", [
    (-3e-5, 3e-9, "F"), (-2.9e-5, 1e-6, "F"), (-3.1e-5, 1e-7, "N"), (-4.6e-5, 1e-9, "N"), (2e-5, 1e-9, "O"),
    (-3e-5, 1.51e-5, "R"), (-3e-5, 1.49e-5, "F"), (-3e-5, -2e-3, "R"), (1e-6, 6e-7, "R")])
def test_readings(d16, reg, reading):
    res, lines = s7.apply_rule(*made_up(d16, reg))
    assert res["all_checks_pass"] and res["reading"] == reading, lines
    assert f"reading: {s7.READINGS[reading]}" in lines
    assert res["D16c"] == pytest.approx(d16, abs=2e-12) and res["R16c"] == pytest.approx(abs(reg), abs=2e-12)


def test_ratio_line_at_two_thirds():
    d14 = s7.SH6_D14C
    for frac, reading in ((0.66, "F"), (0.67, "N")):
        res, lines = s7.apply_rule(*made_up(frac * d14, 1e-9))
        assert res["reading"] == reading, lines


def test_arithmetic_on_made_up_rows():
    inputs = made_up(-3e-5, 2e-7)
    res, lines = s7.apply_rule(*inputs)
    new, old = inputs[0], inputs[1]
    assert res["r"] == pytest.approx(-3e-5 / res["D14c"], rel=1e-6)
    assert res["D16c_chunk150"] == pytest.approx(float(new[150]["S_HR_transformed"])
                                                 - float(old[150]["S_HR_transformed"]), abs=1e-12)
    assert res["noise_growth_14_to_16"] == pytest.approx(1e4, rel=1e-9)
    assert res["R16c_over_R14c"] == pytest.approx(2e-7 / res["R14c"], rel=1e-4)
    assert res["forms"]["EA_prime_plain"]["step_14_to_16"] == pytest.approx(-0.1, abs=1e-9)
    assert "No value, u, total or table changes (rule SH7's use clause)." in lines


def _set(chunk, field, value):
    def f(inputs):
        new, *rest = inputs
        if value is None:
            new[chunk].pop(field)
        else:
            new[chunk][field] = value
        return (new, *rest)
    return f


def _set_old(chunk, field, value):
    def f(inputs):
        new, old, *rest = inputs
        old[chunk][field] = value
        return (new, old, *rest)
    return f


def _set_doc(path, value):
    def f(inputs):
        new, old, sh6_read, ref = inputs
        d = sh6_read
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
        return new, old, sh6_read, ref
    return f


def _threads(value):
    def f(inputs):
        new, *rest = inputs
        new[150]["host"]["omp_num_threads"] = value
        return (new, *rest)
    return f


def _ref(field, value):
    def f(inputs):
        new, old, sh6_read, ref = inputs
        ref[field] = value
        return new, old, sh6_read, ref
    return f


BREAKERS = {
    "1 wrong Omega": (_set(250, "omega", 14), "1_rows"),
    "1 wrong order": (_set(150, "quadrature_n", 10), "1_rows"),
    "1 wrong rule": (_set(150, "rule", "symmetric"), "1_rows"),
    "1 wrong chunk": (_set(150, "chunk", 250), "1_rows"),
    "1 double arithmetic": (_set(250, "arithmetic", None), "1_rows"),
    "1 other noise size": (_set(150, "noise_eps", 1e-12), "1_rows"),
    "1 no summation": (_set(250, "summation", None), "1_rows"),
    "1 other summation": (_set(150, "summation", "sequential"), "1_rows"),
    "1 other N": (_set(150, "N", 988), "1_rows"),
    "1 energies differ": (_set(150, "E", "-2.175229378236791261731"), "1_rows"),
    "1 no host": (_set(150, "host", None), "1_rows"),
    "1 two threads": (_threads("2"), "1_rows"),
    "2 H_R' off": (_set(250, "H_R_prime", "66.0"), "2_row_checks"),
    "2 H_R off": (_set(150, "H_R", "-8.0"), "2_row_checks"),
    "2 psi_g": (_set(150, "psi_g", 2e-6), "2_row_checks"),
    "2 Cauchy-Schwarz": (_set(150, "S_HR_plain", "400.0"), "2_row_checks"),
    "3 Q_f": (_set(150, "Q_f", "16.0"), "3_state_integrals"),
    "3 norm": (_set(250, "norm_ratio", 0.99), "3_state_integrals"),
    "4 SH6 reading": (_set_doc(("reading",), "N"), "4_sh6_reading"),
    "4 SH6 check": (_set_doc(("checks", "6_plain_falls"), False), "4_sh6_reading"),
    "4 SH6 rule": (_set_doc(("rule",), "SH5"), "4_sh6_reading"),
    "4 SH6 not all pass": (_set_doc(("all_checks_pass",), False), "4_sh6_reading"),
    "4 SH6 row value": (_set_doc(("S_HR_long_double", "14 (chunk 150, compensated)"), "203.0"), "4_sh6_reading"),
    "4 SH6 D14c": (_set_doc(("D14c",), -4.6e-5), "4_sh6_reading"),
    "4 SH6 row summation": (_set_old(150, "summation", "sequential"), "4_sh6_reading"),
    "4 SH2 row": (_ref("omega", 10), "4_sh6_reading"),
    "5 plain E'_A rises": (_set(250, "EA_prime_plain", "-16.0"), "5_plain_falls"),
    "5 plain f' rises": (_set(250, "plain_primeprime", "-2590.0"), "5_plain_falls"),
    "6 energy rises": (lambda i: _set(150, "E", "-2.175229378236791261720")(
        _set(250, "E", "-2.175229378236791261720")(i)), "6_energy_falls"),
}


@pytest.mark.parametrize("name", sorted(BREAKERS))
def test_a_failed_check_gives_no_reading(name):
    breaker, check = BREAKERS[name]
    res, lines = s7.apply_rule(*breaker(made_up()))
    assert res["checks"][check] is False, lines
    assert res["all_checks_pass"] is False and res["reading"] is None and res["reading_text"] is None
    assert "rule SH7 gives no reading: a check failed" in lines


def test_missing_inputs_give_no_reading():
    new, old, sh6_read, ref = made_up()
    new[150] = None
    res, _ = s7.apply_rule(new, old, sh6_read, ref)
    assert res["reading"] is None and "SH7 chunk 150" in res["reason"]
    new, old, sh6_read, ref = made_up()
    res, _ = s7.apply_rule(new, old, None, ref)
    assert res["reading"] is None and "SH6 reading file" in res["reason"]
    new, old, sh6_read, ref = made_up()
    old[250] = None
    res, _ = s7.apply_rule(new, old, sh6_read, ref)
    assert res["reading"] is None and "SH6 chunk 250" in res["reason"]


def test_row_command_refuses_a_rerun_and_other_chunks(tmp_path, monkeypatch):
    f = s7.row_file(150, tmp_path)
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(s6, "shr_row_comp", lambda *a, **k: pytest.fail("shr_row_comp must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh7", "row", "--chunk", "150", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s7.main()
    assert f.read_text() == "{}\n"
    monkeypatch.setattr(sys, "argv", ["sh7", "row", "--chunk", "200", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="chunk 250 or 150"):
        s7.main()


def test_reading_command_is_applied_once(tmp_path, monkeypatch):
    (tmp_path / s7.READING_NAME).write_text("{}\n")
    monkeypatch.setattr(s7, "apply_rule", lambda *a, **k: pytest.fail("apply_rule must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh7", "reading", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="applied once"):
        s7.main()


def test_row_command_at_omega_2(tmp_path, monkeypatch):
    r1, r2, r12, w = ep.log_rule(4)
    k = 9000
    monkeypatch.setattr(ep, "log_rule", lambda n: (r1[:k], r2[:k], r12[:k], w[:k]))
    monkeypatch.setattr(s7, "OMEGA", 2)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setattr(sys, "argv", ["sh7", "row", "--chunk", "150", "--outdir", str(tmp_path)])
    s7.main()
    row = json.loads(s7.row_file(150, tmp_path).read_text())["rows"][0]
    assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (2, 8, 150, "log")
    assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and row["summation"] == s7.SUMMATION
    assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"] and row["peak_rss_kB"] > 0
    ref = s6.shr_row_comp(2, n=8, chunk=150, rule="log", log=lambda *a: None)
    for key in s5.FORMS + tuple(s5.STATE_TOLERANCES):
        assert row[key] == ref[key], key


@pytest.mark.skipif(not HAVE_ROWS, reason="SH7's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    for c in s7.CHUNKS:
        row = json.loads(s7.row_file(c).read_text())["rows"][0]
        assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (16, 8, c, "log")
        assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and row["summation"] == s7.SUMMATION
        assert row["N"] == 1413 and row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"]
        assert row["host"]["commit"] and row["peak_rss_kB"] > 0


@pytest.mark.skipif(not HAVE_READING, reason="SH7's reading is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s7.apply_rule(*s7.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads((W5 / s7.READING_NAME).read_text())
    assert (W5 / s7.OUTPUT_NAME).read_text().splitlines()[1:] == lines
