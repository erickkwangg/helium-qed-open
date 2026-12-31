"""Tests of rule SH6 (helium/w5/sh6_shr_ld_comp14.py, W5 run 62): rule SH5's two Omega = 14 rows of S_HR(2^3S) again
with only the summation changed (pairwise within a chunk, Neumaier's compensated sums across chunks; a measurement,
no value).

The summation is tested on its own (exact sums by Fraction) and against SH2's vector function on a small basis with
a truncated quadrature. The reading and its checks are tested on made-up rows built from SH5's committed rows (the
numbers mean nothing). SH5's and SH2's committed inputs must pass as they stand. SH6's own rows, once committed, are
checked for being the named rows; the reading, once committed, is reproduced."""

import copy
import json
import pathlib
import sys
from fractions import Fraction

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sh6_shr_ld_comp14 as s6  # noqa: E402
import sh5_shr_ld_omega14 as s5  # noqa: E402
import sh3_shr_double12 as s3  # noqa: E402
import sh2_shr_ld as sh2  # noqa: E402
import sh1_shr as sh1  # noqa: E402
import ea_prime as ep  # noqa: E402

LD = np.longdouble
HAVE_ROWS = all(s6.row_file(c).exists() for c in s6.CHUNKS)
HAVE_READING = HAVE_ROWS and (W5 / s6.READING_NAME).exists()


def exact_sum(col):
    return sum(Fraction(*x.as_integer_ratio()) for x in col)


def made_up(d14=-6.5e-5, reg=3e-9):
    """SH6-like rows made from SH5's committed rows: the summation set, S_HR transformed = SH2's Omega = 12 value + d14
    (+ reg at chunk 150), a host record with one thread."""
    new, old, sh5_read, ref, val, s10 = s6.load_inputs(base=pathlib.Path("/nonexistent"))
    out = {}
    for c in s6.CHUNKS:
        r = copy.deepcopy(old[c])
        r["summation"] = s6.SUMMATION
        r["S_HR_transformed"] = f"{float(ref['S_HR_transformed']) + d14 + (reg if c == 150 else 0.0):.12f}"
        r["host"] = {"cpu": "made-up CPU", "omp_num_threads": "1"}
        out[c] = r
    return out, old, sh5_read, ref, val, s10


def test_rule_constants():
    assert (s6.OMEGA, s6.ORDER, s6.CHUNKS, s6.VALUE_CHUNK) == (14, 8, (250, 150), 250)
    assert s6.SUMMATION == "pairwise within chunks, Neumaier across chunks"
    assert s6.row_file(250).name == "omega14_n8_chunk250.json" and s6.row_file(150).parent.name == "sh6_rows"
    assert set(s6.READINGS) == set(s5.READINGS) == {"R", "F", "N", "O"}


def test_pairwise_sum_is_the_sum_and_more_accurate():
    rng = np.random.default_rng(7)
    X = (rng.standard_normal((3000, 12)) * np.exp(3 * rng.standard_normal((3000, 12)))).astype(LD)
    p, q = s6.psum(X), X.sum(axis=0)
    ex = [exact_sum(X[:, j]) for j in range(X.shape[1])]
    err_p = [abs(Fraction(*p[j].as_integer_ratio()) - ex[j]) / abs(ex[j]) for j in range(12)]
    err_q = [abs(Fraction(*q[j].as_integer_ratio()) - ex[j]) / abs(ex[j]) for j in range(12)]
    assert max(err_p) < 1e-16 and max(err_q) < 1e-15
    assert sorted(err_p)[6] < sorted(err_q)[6]                 # the median error is smaller


def test_neumaier_recovers_what_plain_summation_loses():
    acc = s6.Neumaier(2)
    plain = np.zeros(2, dtype=LD)
    for x in ([1e20, 3.0], [1.0, 1e20], [-1e20, -1e20], [0.5, 0.25]):
        v = np.array(x, dtype=LD)
        acc.add(v)
        plain += v
    assert list(acc.value()) == [LD(1.5), LD(3.25)]
    assert list(plain) != [LD(1.5), LD(3.25)]


def test_vectors_equal_sh2s_on_a_small_basis(monkeypatch):
    r1, r2, r12, w = ep.log_rule(4)
    k = 9000
    monkeypatch.setattr(ep, "log_rule", lambda n: (r1[:k], r2[:k], r12[:k], w[:k]))
    st = sh1.solve_state("2^3S", 4, prec=512)
    b0, bp0, g0, s0 = sh2.vectors_shr_ld(st, st.energy.mid(), n=8, chunk=250)
    b1, bp1, g1, s1 = s6.vectors_shr_comp(st, st.energy.mid(), n=8, chunk=250)
    for x, y in ((b1, b0), (bp1, bp0), (g1, g0)):
        assert x.dtype == LD and float(np.max(np.abs(x - y)) / np.max(np.abs(y))) < 1e-17
    assert s1 == s0


def test_row_function_restores_sh2s_vector_function(monkeypatch):
    seen = []
    monkeypatch.setattr(sh2, "shr_row_ld", lambda *a, **k: seen.append(sh2.vectors_shr_ld) or {"x": 1})
    original = sh2.vectors_shr_ld
    row = s6.shr_row_comp(2, n=8, chunk=150, log=lambda *a: None)
    assert seen == [s6.vectors_shr_comp] and sh2.vectors_shr_ld is original
    assert row == {"x": 1, "summation": s6.SUMMATION}

    def boom(*a, **k):
        raise RuntimeError("boom")
    monkeypatch.setattr(sh2, "shr_row_ld", boom)
    with pytest.raises(RuntimeError):
        s6.shr_row_comp(2)
    assert sh2.vectors_shr_ld is original


@pytest.mark.parametrize("d14,reg,reading", [
    (-6.5e-5, 3e-9, "N"), (-4.68e-5, 1e-7, "F"), (-3e-5, 1e-6, "F"), (2e-5, 1e-9, "O"), (-6.5e-5, 3.3e-5, "R"),
    (-6.5e-5, 3.2e-5, "N"), (-1e-6, -6e-7, "R")])
def test_readings(d14, reg, reading):
    res, lines = s6.apply_rule(*made_up(d14, reg))
    assert res["all_checks_pass"] and res["reading"] == reading, lines
    assert f"reading: {s6.READINGS[reading]}" in lines
    assert res["D14c"] == pytest.approx(d14, abs=2e-12) and res["R14c"] == pytest.approx(abs(reg), abs=2e-12)


def test_arithmetic_on_made_up_rows():
    inputs = made_up(-5e-5, 2e-7)
    res, lines = s6.apply_rule(*inputs)
    old = inputs[1]
    s12 = float(inputs[3]["S_HR_transformed"])
    assert res["minus_SH5"]["250"] == pytest.approx(s12 - 5e-5 - float(old[250]["S_HR_transformed"]), abs=2e-12)
    assert res["R14_SH5"] == pytest.approx(4.0022355e-5, abs=1e-11)
    assert res["r"] == pytest.approx(5e-5 / 7.037168799683968e-05, rel=1e-7)
    assert "No value, u, total or table changes (rule SH6's use clause)." in lines


def _set(chunk, field, value):
    def f(inputs):
        new, *rest = inputs
        if value is None:
            new[chunk].pop(field)
        else:
            new[chunk][field] = value
        return (new, *rest)
    return f


def _set_doc(which, path, value):
    def f(inputs):
        new, old, sh5_read, ref, val, s10 = inputs
        d = {"sh5": sh5_read, "sh2": val}[which]
        for k in path[:-1]:
            d = d[k]
        d[path[-1]] = value
        return new, old, sh5_read, ref, val, s10
    return f


def _threads(value):
    def f(inputs):
        new, *rest = inputs
        new[250]["host"]["omp_num_threads"] = value
        return (new, *rest)
    return f


BREAKERS = {
    "1 wrong Omega": (_set(250, "omega", 12), "1_rows"),
    "1 wrong order": (_set(150, "quadrature_n", 10), "1_rows"),
    "1 wrong chunk": (_set(150, "chunk", 250), "1_rows"),
    "1 double arithmetic": (_set(250, "arithmetic", None), "1_rows"),
    "1 other noise size": (_set(150, "noise_eps", 1e-12), "1_rows"),
    "1 no summation": (_set(250, "summation", None), "1_rows"),
    "1 other summation": (_set(150, "summation", "sequential"), "1_rows"),
    "1 other N": (_set(150, "N", 987), "1_rows"),
    "1 other E": (_set(250, "E", "-2.175229378236791261729"), "1_rows"),
    "1 no host": (_set(150, "host", None), "1_rows"),
    "1 two threads": (_threads("2"), "1_rows"),
    "2 H_R' off": (_set(250, "H_R_prime", "66.0"), "2_row_checks"),
    "2 psi_g": (_set(150, "psi_g", 2e-6), "2_row_checks"),
    "2 Cauchy-Schwarz": (_set(150, "S_HR_plain", "400.0"), "2_row_checks"),
    "3 Q_f": (_set(150, "Q_f", "16.0"), "3_state_integrals"),
    "3 norm": (_set(250, "norm_ratio", 0.99), "3_state_integrals"),
    "4 SH5 reading": (_set_doc("sh5", ("reading",), "N"), "4_sh5_reading"),
    "4 SH5 check": (_set_doc("sh5", ("checks", "6_energy_falls"), False), "4_sh5_reading"),
    "4 SH5 rule": (_set_doc("sh5", ("rule",), "SH4"), "4_sh5_reading"),
    "4 SH5 row value": (_set_doc("sh5", ("S_HR_long_double", "14 (chunk 150)"), "203.0"), "4_sh5_reading"),
    "5 SH2 noise": (_set_doc("sh2", ("u_parts", "noise"), "1.91e-04"), "5_sh2_inputs"),
    "5 SH2 step": (_set_doc("sh2", ("steps", "omega_10_to_12"), -7.1e-5), "5_sh2_inputs"),
    "6 plain E'_A rises": (_set(250, "EA_prime_plain", "-16.0"), "6_plain_falls"),
}


@pytest.mark.parametrize("name", sorted(BREAKERS))
def test_a_failed_check_gives_no_reading(name):
    breaker, check = BREAKERS[name]
    res, lines = s6.apply_rule(*breaker(made_up()))
    assert res["checks"][check] is False, lines
    assert res["all_checks_pass"] is False and res["reading"] is None and res["reading_text"] is None
    assert "rule SH6 gives no reading: a check failed" in lines


def test_missing_inputs_give_no_reading():
    new, old, sh5_read, ref, val, s10 = made_up()
    new[150] = None
    res, _ = s6.apply_rule(new, old, sh5_read, ref, val, s10)
    assert res["reading"] is None and "SH6 chunk 150" in res["reason"]
    new, old, sh5_read, ref, val, s10 = made_up()
    res, _ = s6.apply_rule(new, old, None, ref, val, s10)
    assert res["reading"] is None and "SH5 reading file" in res["reason"]


def test_row_command_refuses_a_rerun_and_other_chunks(tmp_path, monkeypatch):
    f = s6.row_file(150, tmp_path)
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(s6, "shr_row_comp", lambda *a, **k: pytest.fail("shr_row_comp must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh6", "row", "--chunk", "150", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s6.main()
    assert f.read_text() == "{}\n"
    monkeypatch.setattr(sys, "argv", ["sh6", "row", "--chunk", "300", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="chunk 250 or 150"):
        s6.main()


def test_reading_command_is_applied_once(tmp_path, monkeypatch):
    (tmp_path / s6.OUTPUT_NAME).write_text("x\n")
    monkeypatch.setattr(s6, "apply_rule", lambda *a, **k: pytest.fail("apply_rule must not be called"))
    monkeypatch.setattr(sys, "argv", ["sh6", "reading", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="applied once"):
        s6.main()


def test_row_command_at_omega_2(tmp_path, monkeypatch):
    r1, r2, r12, w = ep.log_rule(4)
    k = 9000
    monkeypatch.setattr(ep, "log_rule", lambda n: (r1[:k], r2[:k], r12[:k], w[:k]))
    monkeypatch.setattr(s6, "OMEGA", 2)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setattr(sys, "argv", ["sh6", "row", "--chunk", "250", "--outdir", str(tmp_path)])
    s6.main()
    row = json.loads(s6.row_file(250, tmp_path).read_text())["rows"][0]
    assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (2, 8, 250, "log")
    assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and row["summation"] == s6.SUMMATION
    assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"]
    ref = sh2.shr_row_ld(2, n=8, chunk=250, rule="log", log=lambda *a: None)
    for key in s5.FORMS:
        assert float(row[key]) == pytest.approx(float(ref[key]), rel=1e-11, abs=1e-12), key
    for key in s5.STATE_TOLERANCES:
        assert row[key] == ref[key], key


@pytest.mark.skipif(not HAVE_ROWS, reason="SH6's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    for c in s6.CHUNKS:
        row = json.loads(s6.row_file(c).read_text())["rows"][0]
        old = json.loads(s5.row_file(c).read_text())["rows"][0]
        assert (row["omega"], row["quadrature_n"], row["chunk"], row["rule"]) == (14, 8, c, "log")
        assert row["arithmetic"] == "longdouble" and row["noise_eps"] == 1e-16 and row["summation"] == s6.SUMMATION
        assert row["N"] == old["N"] == 988 and row["E"] == old["E"]
        assert row["host"]["omp_num_threads"] == "1" and row["host"]["cpu"] and row["host"]["commit"]


@pytest.mark.skipif(not HAVE_READING, reason="SH6's reading is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s6.apply_rule(*s6.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads((W5 / s6.READING_NAME).read_text())
    assert (W5 / s6.OUTPUT_NAME).read_text().splitlines()[1:] == lines
