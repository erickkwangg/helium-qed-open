"""Tests of rule SQ2 (helium/w5/sq2_order6.py, W5 run 56): rows of S_HR(2^3P) at quadrature order 6 at Omega = 8,
10 and 12, a test of whether the quadrature's error moves with the basis by as much as the basis step D12 (a
measurement and a reading, no value).

Fast tests: the rule's `part` and `combine` commands at Omega = 2 on a truncated quadrature (monkeypatched, as
tests/test_w5_sp9.py does); the reading and every check on made-up rows built from the committed order-8 rows; the
committed inputs. Once SQ2's rows are committed, its parts, rows and reading are checked too."""

import copy
import json
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sq2_order6 as q2  # noqa: E402
import sp6_shr_p_ld as s6  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROWS = all(q2.row_file(o).exists() for o in q2.NEW_ROWS) and q2.READING_FILE.exists()


def truncated_rule(n_keep=9000):
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


def committed():
    return {k: json.loads(f.read_text()) for k, f in q2.committed_files().items()}


def sp8_value():
    return json.loads(q2.SP8_VALUE_FILE.read_text())


def made_up(delta6, old=None):
    """New rows at Omega = 8, 10, 12 built from the committed order-8 rows: the "both" value lowered by delta6[Omega]
    (and its smooth part by a tenth of it), order 6, the parts' record as combine writes it."""
    old = committed() if old is None else old
    new = {}
    for o, K in q2.NEW_ROWS.items():
        r = copy.deepcopy(old[(o, 8)])
        r["quadrature_n"] = q2.ORDER
        r["arithmetic"], r["noise_ld"] = "longdouble", True
        r["sp6_parts"] = {"of": K, "check": "parts 0..%d of %d cover chunks 0..613 once" % (K - 1, K),
                          "E_parts": r["E"], "N_parts": r["N"], "threads": ["1"] * K, "seconds_parts": [1] * K}
        r["forms"]["both"]["value"] -= delta6[o]
        r["forms"]["both"]["smooth"] -= delta6[o] / 10
        r["forms"]["both"]["scalar"] -= 0.9 * delta6[o]
        r["norm_ratio"], r["checkC3_rel"], r["checkC4_gPq_rel"] = 1 - 2.3e-6, 1.8e-5, 1.9e-5
        new[o] = r
    return new, old


BITS = {o: [64] for o in q2.NEW_ROWS}
FLAT = {8: 3.3577e-3, 10: 3.3577e-3, 12: 3.3577e-3}


def test_rule_constants():
    assert (q2.ORDER, q2.CHUNK) == (6, 1500) and q2.NEW_ROWS == {8: 1, 10: 2, 12: 4}
    assert q2.N_BY_OMEGA == {2: 20, 8: 330, 10: 572, 12: 910}
    assert (q2.TOL_NORM6, q2.TOL_C3_6, q2.TOL_C4_6) == (1e-4, 1e-3, 1e-3)
    assert (q2.A_FRACTION, q2.B_FRACTION) == (0.1, 0.5)
    assert q2.row_file(12).name == "omega12_n6_chunk1500.json" and q2.ROWS_DIR.name == "sq2_rows"
    assert q2.part_file(10, 1).name == "omega10_n6_chunk1500_part1of2.json"
    assert ep.log_rule.__defaults__[1] == 90.0             # the outer radius every row uses


def test_order6_has_the_planned_size():
    """Order 6 has 614 chunks of 1500 (919,656 points), order 8 1454: the rule's cost estimate."""
    n6 = ep.log_rule(6)[0].size
    assert n6 == 919656 and -(-n6 // 1500) == 614


@pytest.fixture(scope="module")
def small_row(tmp_path_factory):
    """The rule's `part` (two parts) and `combine` commands at Omega = 2 on a truncated order-4 rule."""
    mp = pytest.MonkeyPatch()
    rule = truncated_rule()
    mp.setattr(ep, "log_rule", lambda n: rule)
    mp.setattr(q2, "NEW_ROWS", {2: 2})
    d = tmp_path_factory.mktemp("sq2")
    for k in range(2):
        mp.setattr(sys, "argv", ["sq2_order6.py", "part", "--omega", "2", "--part", str(k), "--outdir", str(d)])
        q2.main()
    mp.setattr(sys, "argv", ["sq2_order6.py", "combine", "--omega", "2", "--outdir", str(d)])
    q2.main()
    row = json.loads(q2.row_file(2, d).read_text())
    parts = q2.load_parts(2, d / "parts")
    mp.undo()
    return row, parts


def test_part_and_combine(small_row):
    row, parts = small_row
    assert (row["omega"], row["quadrature_n"], row["chunk"], row["N"]) == (2, 6, 1500, 20)
    assert row["arithmetic"] == "longdouble" and row["noise_ld"] is True
    assert row["sp6_parts"]["of"] == 2 and row["sp6_parts"]["check"].startswith("parts 0..1 of 2")
    assert row["E"] == committed()[(2, 6)]["E"]
    assert [p["part"] for p in parts] == [0, 1] and {p["longdouble_mantissa_bits"] for p in parts} == {64}
    assert all(p["quadrature_n"] == 6 and "rule SQ2" in p["label"] for p in parts)
    assert "rule SQ2" in row["label"] and len(row["noise_changes_both"]) == 3


def test_reading_A_B_C():
    sp8v = sp8_value()
    new, old = made_up(FLAT)
    res = q2.apply_rule(new, old, sp8v, BITS)
    assert all(res["checks"].values()) and res["reading"] == "A" and res["X12"] == 0
    d12 = sp8v["D12"]
    for big, want in ((1e-3, "B"), (4e-4, "C"), (1e-4, "A"), (-1e-3, "B")):
        new, old = made_up({8: 3.3577e-3, 10: 3.3577e-3, 12: 3.3577e-3 + big})
        res = q2.apply_rule(new, old, sp8v, BITS)
        assert res["reading"] == want, big
        q = max(abs(res["q_by_omega"][2]), abs(res["q_by_omega"][8]))
        assert res["q"] == q and abs(res["X12"] - q * abs(big)) <= 1e-12
        assert abs(res["Delta12"] - big) <= 1e-12 and res["D12"] == d12
        assert res["line_A"] == 0.1 * abs(d12) and res["line_B"] == 0.5 * abs(d12)


def test_measurement_by_hand():
    """delta6, delta8 and q redone without the rule's functions."""
    old = committed()
    new, _ = made_up({8: 3.30e-3, 10: 3.31e-3, 12: 3.33e-3}, old)
    res = q2.apply_rule(new, old, sp8_value(), BITS)
    v = {k: r["forms"]["both"]["value"] for k, r in old.items()}
    d6_2 = v[(2, 8)] - v[(2, 6)]
    d8_2, d8_8 = v[(2, 10)] - v[(2, 8)], v[(8, 10)] - v[(8, 8)]
    assert res["delta6"]["value"][2] == d6_2 and abs(res["delta6"]["value"][12] - 3.33e-3) < 1e-12
    assert res["q_by_omega"][2] == d8_2 / d6_2
    assert abs(res["q_by_omega"][8] - d8_8 / 3.30e-3) < 1e-9
    assert abs(res["Delta10"] - 1e-5) < 1e-12 and abs(res["Delta12"] - 2e-5) < 1e-12
    assert abs(res["delta6"]["smooth"][10] - 3.31e-4) < 1e-12


def _break(what):
    new, old = made_up(FLAT)
    sp8v, bits = sp8_value(), dict(BITS)
    if what == "of":
        new[12]["sp6_parts"]["of"] = 3
    elif what == "check_text":
        new[10]["sp6_parts"]["check"] = "the parts do not cover"
    elif what == "order":
        new[8]["quadrature_n"] = 8
    elif what == "energy":
        new[12]["E"] = "-2.133164190777730619045"
    elif what == "N":
        new[10]["N"] = 571
    elif what == "noise_ld":
        new[12]["noise_ld"] = False
    elif what == "arithmetic":
        new[8]["arithmetic"] = "double"
    elif what == "bits":
        bits[12] = [53]
    elif what == "norm":
        new[10]["norm_ratio"] = 1 + 2e-4
    elif what == "c3":
        new[12]["checkC3_rel"] = 2e-3
    elif what == "c4":
        new[8]["checkC4_lap_rel"] = -2e-3
    elif what == "old_N":
        old[(8, 10)]["N"] = 331
    elif what == "old_E":
        old[(2, 10)]["E"] = "-2.133097251907088987523"
    elif what == "old_order":
        old[(12, 8)]["quadrature_n"] = 10
    elif what == "old_ld":
        old[(10, 8)]["noise_ld"] = False
    elif what == "sp8_D12":
        sp8v["D12"] = sp8v["D12"] * (1 + 1e-12)
    elif what == "sp8_rule":
        sp8v["rule"] = "SP9"
    elif what == "sp8_s8":
        sp8v["s_8"] = sp8v["s_8"] + 1e-9
    elif what == "steps":
        new, old = made_up({8: 5e-5, 10: 5e-5, 12: 5e-5})
    else:
        raise ValueError(what)
    return q2.apply_rule(new, old, sp8v, bits)


WAYS = {"of": "1_rows", "check_text": "1_rows", "order": "1_rows", "energy": "1_rows", "N": "1_rows",
        "noise_ld": "1_rows", "arithmetic": "1_rows", "bits": "1_rows", "norm": "2_norm", "c3": "3_c3_c4",
        "c4": "3_c3_c4", "old_N": "4_committed_rows", "old_E": "4_committed_rows", "old_order": "4_committed_rows",
        "old_ld": "4_committed_rows", "sp8_D12": "4_committed_rows", "sp8_rule": "4_committed_rows",
        "sp8_s8": "4_committed_rows", "steps": "5_order_steps_fall"}


@pytest.mark.parametrize("what", sorted(WAYS))
def test_one_check_fails(what):
    res = _break(what)
    assert res["reading"] is None
    failed = [k for k, ok in res["checks"].items() if not ok]
    assert WAYS[what] in failed, (what, failed)


def test_missing_inputs():
    new, old = made_up(FLAT)
    for drop in ("new", "old", "sp8", "bits"):
        n2, o2, s2, b2 = dict(new), dict(old), sp8_value(), dict(BITS)
        if drop == "new":
            n2[10] = None
        elif drop == "old":
            o2[(2, 6)] = None
        elif drop == "sp8":
            s2 = None
        else:
            b2[12] = None
        res = q2.apply_rule(n2, o2, s2, b2)
        assert res["reading"] is None and res["checks"] == {"inputs_present": False}, drop


def test_reading_without_rows_gives_none(tmp_path):
    """Without the rows the rule gives no reading; it still writes its two files, saying what is missing."""
    res, lines = q2.reading(rows_dir=tmp_path, reading_file=tmp_path / "r.json", output_file=tmp_path / "o.txt")
    assert res["reading"] is None and (tmp_path / "r.json").exists()
    assert "missing" in lines[-1]


def test_committed_inputs():
    """The committed rows the rule names exist and pass check (4) as they stand."""
    old = committed()
    new, _ = made_up(FLAT, old)
    res = q2.apply_rule(new, old, sp8_value(), BITS)
    assert res["checks"]["4_committed_rows"] is True and res["checks"]["5_order_steps_fall"] is True
    assert abs(res["D12"] - (-4.070e-5)) < 1e-8 and abs(res["D10"] - 1.907e-5) < 1e-8
    d6_2 = res["delta6"]["value"][2]
    assert abs(d6_2 - 3.3577e-3) < 1e-6                     # NOTES 59b: +3.36e-3 at Omega = 2
    assert abs(res["q_by_omega"][2] - 0.02551) < 1e-4


@pytest.mark.skipif(not HAVE_ROWS, reason="SQ2's rows are not committed yet")
def test_committed_parts_and_rows():
    for o, K in q2.NEW_ROWS.items():
        parts = q2.load_parts(o, q2.PARTS_DIR)
        assert parts is not None and [p["part"] for p in parts] == list(range(K))
        assert all(p["of"] == K and p["quadrature_n"] == 6 and p["omega"] == o for p in parts)
        assert {p["longdouble_mantissa_bits"] for p in parts} == {64}
        row = json.loads(q2.row_file(o).read_text())
        assert row["N"] == q2.N_BY_OMEGA[o] and row["sp6_parts"]["of"] == K
        # the parts' vectors have the row's size (rebuilding the row from them is a 512-bit solve, not done here)
        b = s6.add_parts(parts)[0]
        assert b.shape == (row["N"],)


@pytest.mark.skipif(not HAVE_ROWS, reason="SQ2's rows are not committed yet")
def test_committed_reading_reproduced(tmp_path):
    res, lines = q2.reading(reading_file=tmp_path / "r.json", output_file=tmp_path / "o.txt")
    assert (tmp_path / "r.json").read_text() == q2.READING_FILE.read_text()
    assert (tmp_path / "o.txt").read_text() == q2.OUTPUT_FILE.read_text()
    assert res["reading"] in ("A", "B", "C") or res["reading"] is None
