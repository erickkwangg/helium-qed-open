"""Tests for task C0c, the blind re-assembly of PYP21 Table 5 (helium/checks/c0c/)."""
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "helium" / "checks" / "c0c" / "c0c_reassemble.py"


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("c0c_reassemble", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@pytest.fixture(scope="module")
def res(mod):
    return mod.compute(mod.Inputs(mod.read_records(mod.YAML)))


def test_inputs_complete(mod):
    inp = mod.Inputs(mod.read_records(mod.YAML))
    for st in ("2^3S", "2^3P"):
        assert len(inp.Q[st]) == 64
        assert set(inp.L[st]) == {"L1", "L2", "L3"}
    assert len(inp.sec["2^3S"]) == 5 and len(inp.sec["2^3P"]) == 9
    assert [mod.classify_second_order(r["location"]) for r in inp.sec["2^3S"]] == ["A", "exch", "B", "C", "D"]
    assert [mod.classify_second_order(r["location"]) for r in inp.sec["2^3P"]] == \
        ["A", "exch", "B", "B", "C", "C", "D", "D", "D"]
    # 26 entries plus the two "Prev. theory" values of the last row (not part of the re-assembly)
    assert len(inp.t5) == 28
    assert sum(1 for (row, _st) in inp.t5 if row.startswith("Prev. theory")) == 2


def test_e0_matches_korobov(res):
    # E0(2^3S) from PYP21 Table 6 agrees with Aznabaev, Bekbaev & Korobov (2018), Table II
    assert abs(res["inputs"]["2^3S"]["E0"] - (-2.175229378236791)) < 1e-9


def test_spin_traces(mod):
    line = mod.spin_trace_check()[0]
    assert line.count("OK") == 3 and "FAIL" not in line


def test_all_rows_twice_reproduces_table5(res):
    s3 = res["scenarios"]["S3: beta negative, 1/pi restored, all spin-dependent rows twice"]
    assert s3["counts"] == {"match": 21, "last-digit": 5, "differs": 0}
    last = sorted((e["row"], e["state"]) for e in s3["entries"] if e["verdict"] == "last-digit")
    assert last == sorted([("E_VP", "2^3S"), ("E_rad2", "2^3S"), ("E_rad2", "He+(1S)"),
                           ("E_exch", "2^3P"), ("E7", "He+(1S)")])


def test_other_readings_fail(res):
    for name in ("S1: beta negative, 1/pi restored, rows once",
                 "S2: beta negative, 1/pi restored, only Q_D rows twice"):
        se = [e for e in res["scenarios"][name]["entries"] if e["row"] == "E_SE" and e["state"] != "He+(1S)"]
        assert all(e["verdict"] == "DIFFERS" for e in se)


def test_multiplier_is_two(res):
    for st in ("2^3S", "2^3P"):
        d = res["detail"][st]
        assert abs(d["need"] - 2) <= d["need_rad"]
        assert abs(d["need"] - 1) > d["need_rad"]


def test_he_plus_constants(res):
    # beta < 0 gives the hydrogenic 1S self-energy constant A60 = -30.924 149 46...
    assert abs(res["A60_implied"]["beta_negative"] + 30.92414946) < 1e-8
    assert abs(res["he_plus"]["E_VP (line 2215 with 1/pi)"] + 34.716) < 0.001


def test_angular_prefactors():
    """Printed B and C rows equal their part of PYP21 lines 369-381; Q_D rows are half of it."""
    spec = importlib.util.spec_from_file_location(
        "angular_check", ROOT / "helium" / "checks" / "c0c" / "angular_check.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    ratios = dict(m.rows())
    assert len(ratios) == 10
    for name, r in ratios.items():
        expected = 0.5 if " D, " in name else 1.0
        assert abs(r - expected) < 1e-12, name


def test_operator_spot_check():
    """PYP21r's H''(5)_SE equals the kappa-linear part of PYP21's H_fs (numerical spot check)."""
    spec = importlib.util.spec_from_file_location(
        "operator_check", ROOT / "helium" / "checks" / "c0c" / "operator_check.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    assert m.spot_check() < 1e-30
    # and the compared operator is not trivially zero
    vals = {v: m.sp.Rational(i + 3, 7) for i, v in enumerate(sorted(m.h5_pyp21r().free_symbols, key=str))}
    assert abs(float(m.h5_pyp21r().diff(m.k).evalf(30, subs=vals))) > 1e-6
