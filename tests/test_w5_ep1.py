"""Task W5, run 84: rule EP1 (helium/w5/ep1_e4_p.py), E4 = <H'^(4)> of 2^3P by R3's regularized formula from H3's
and H5's stored operators and R3's orbit-orbit quadrature. Estimates; the tests check the code and the committed
files, not the physics of the value."""

import copy
import json
import pathlib
import subprocess
import sys

import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import ep1_e4_p as rule  # noqa: E402

HAVE_ROWS = all(rule.row_file(om).exists() for om in rule.PRODUCTION)
HAVE_VALUE = rule.VALUE_FILE.exists() and rule.OUTPUT_FILE.exists()


def _dry():
    rows, ops, w3, pyp16 = rule.dry_inputs()
    return copy.deepcopy(rows), copy.deepcopy(ops), w3, pyp16


def test_production_set():
    assert rule.PRODUCTION == {10: (10, 12), 12: (10,), 14: (10,)}
    assert rule.ROW_OMEGAS == (10, 12, 14) and rule.VALUE_OMEGA == 14 and rule.TAIL_OMEGAS == (16, 18)
    assert (rule.RMAX, rule.CHUNK, rule.PREC) == (90.0, 4000, 512)


def test_formula_is_r3s_by_hand():
    # e4_triplet_s as rule EP1 calls it, against the formula written out (Z = 2)
    op = {"Q1": "15.8193", "Q8": 0.094, "Q11": 4.01, "Q12": 0.55, "Q13": 0.32, "Q27": 1.198,
          "E": "-2.1331641907"}
    oo = sp.Float("0.0123", 17)
    Q = {k: sp.Float(str(op[k]), 25) for k in ("Q1", "Q8", "Q11", "Q12", "Q13", "Q27")}
    E = sp.Float(op["E"], 25)
    v2 = 8 * (Q["Q11"] + Q["Q12"]) - 8 * Q["Q13"] + Q["Q8"]
    by_hand = -(4 * (v2 - 3 * E**2) - 2 * Q["Q27"]) / 8 + Q["Q1"] / 2 - oo / 2
    assert abs(rule.e4_of(op, oo) - by_hand) < 1e-14
    assert rule.slope_oo(op) == sp.Rational(-1, 2)


def test_dry_run_passes_and_writes_nothing(tmp_path):
    before = {f: f.read_bytes() for f in (rule.VALUE_FILE, rule.OUTPUT_FILE) if f.exists()}
    out = subprocess.run([sys.executable, str(W5 / "ep1_e4_p.py"), "value", "--dry-run"], capture_output=True,
                         text=True, check=True).stdout
    assert out.startswith("DRY RUN (made-up inputs)") and "FAIL" not in out and "E4(2^3P) = " in out
    after = {f: f.read_bytes() for f in (rule.VALUE_FILE, rule.OUTPUT_FILE) if f.exists()}
    assert after == before


def test_u_terms_on_made_up_inputs():
    rows, ops, w3, pyp16 = _dry()
    data, _ = rule.apply_rule(rows, ops, w3, pyp16)
    assert data["all_checks_pass"]
    t = data["u_terms"]
    assert data["u"] == pytest.approx(sum(t.values()), rel=1e-15)
    assert t["basis"] == pytest.approx(2 * abs(data["steps"][1]), rel=1e-12)
    d_order = abs(rows[10]["quadrature"]["12"]["orbit_orbit"] - rows[10]["quadrature"]["10"]["orbit_orbit"])
    assert t["order"] == pytest.approx(d_order / 2, rel=1e-6)
    v = data["value"]
    assert t["tail"] == pytest.approx(max(abs(float(x) - v) for x in data["tail_rows"].values()), rel=1e-9)
    assert v == pytest.approx(float(data["rows"][-1]["E4"]), rel=1e-15)
    assert data["RA"]["reading"] == "inconsistent" and data["u_below_w3"] is False and "RB" not in data


@pytest.mark.parametrize("how", ["energy", "n_mismatch", "q24", "norm_h5", "norm_exact", "order", "oo_step",
                                 "steps_grow", "virial"])
def test_each_check_stops_the_rule(how):
    rows, ops, w3, pyp16 = _dry()
    if how == "energy":
        rows[12]["E"] = str(sp.Float(rows[12]["E"], 25) + sp.Float("1e-18", 25))
    elif how == "n_mismatch":
        rows[14]["N"] += 1
    elif how == "q24":
        rows[14]["quadrature"]["10"]["Q24_check"] += 1e-9
    elif how == "norm_h5":
        ops[10]["norm_quadrature"] *= 1 + 1e-9
        ops[10]["norm_exact"] *= 1 + 1e-9
    elif how == "norm_exact":
        ops[12]["norm_exact"] *= 1 + 1e-7
    elif how == "order":
        rows[10]["quadrature"]["12"]["orbit_orbit"] += 1e-7
    elif how == "oo_step":
        rows[14]["quadrature"]["10"]["orbit_orbit"] += 1e-6
    elif how == "steps_grow":
        ops[14]["Q1"] = "14.0"
    elif how == "virial":
        ops[12]["T"] = str(-float(ops[12]["E"]) + 1e-8)
    data, text = rule.apply_rule(rows, ops, w3, pyp16)
    assert data["all_checks_pass"] is False and data["value"] is None and data["u"] is None
    assert "RA" not in data and "gives no value" in text
    assert sum(not c["pass"] for c in data["checks"].values()) >= 1


def test_rows_refuse_what_is_not_production(tmp_path):
    with pytest.raises(SystemExit):
        rule.run_row(16, (10,), tmp_path / "x.json")
    with pytest.raises(SystemExit):
        rule.run_row(10, (10,), tmp_path / "x.json")       # (10, 12) belongs to the Omega = 10 row
    with pytest.raises(SystemExit):
        rule.load_rows(tmp_path)                           # no rows at all
    rows, *_ = rule.dry_inputs()
    for om, r in rows.items():
        bad = dict(r, rule="EP0") if om == 12 else r
        rule.row_file(om, tmp_path).write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        rule.load_rows(tmp_path)


def test_w3_reference_is_the_one_named(tmp_path, monkeypatch):
    value, u = rule.load_w3()
    assert u == rule.W3_U and value == pytest.approx(-1.96735613348, abs=1e-10)
    d = json.loads(rule.W3_FILE.read_text())
    d["rule"]["inputs"]["E4"]["u"] = 2e-5
    f = tmp_path / "el1_d1_23P.json"
    f.write_text(json.dumps(d))
    monkeypatch.setattr(rule, "W3_FILE", f)
    with pytest.raises(SystemExit):
        rule.load_w3()


def test_stored_operators_are_h3s_and_h5s():
    ops = rule.load_operators()
    h3 = {r["omega"]: r for r in json.loads(rule.H3_FILE.read_text())["runs"]}
    for om in rule.ROW_OMEGAS + rule.TAIL_OMEGAS:
        assert ops[om]["E"] == h3[om]["exact"]["E"] == ops[om]["E_h5"]
        assert ops[om]["Q1"] == h3[om]["exact"]["Q1"] and ops[om]["quadrature_n"] == rule.N_MAIN
    assert rule.load_pyp16() == "-1.967358377"


@pytest.mark.skipif(not HAVE_ROWS, reason="rule EP1's production rows are not committed yet")
def test_committed_rows_are_production_rows():
    rows = rule.load_rows()
    h3 = {r["omega"]: r for r in json.loads(rule.H3_FILE.read_text())["runs"]}
    for om, r in rows.items():
        assert abs(sp.Float(r["E"], 25) - sp.Float(h3[om]["exact"]["E"], 25)) <= 1e-20
        assert r["N"] == h3[om]["N"]
        for n, q in r["quadrature"].items():
            assert set(q) == {"orbit_orbit", "Q24_check", "norm_quadrature", "npoints", "seconds"}


@pytest.mark.skipif(not (HAVE_ROWS and HAVE_VALUE), reason="rule EP1 has not been applied yet")
def test_rule_reproduces_the_committed_value_and_output():
    data, text = rule.apply_rule(rule.load_rows(), rule.load_operators(), rule.load_w3(), rule.load_pyp16())
    assert data == json.loads(rule.VALUE_FILE.read_text())
    assert text == rule.OUTPUT_FILE.read_text()


@pytest.mark.skipif(not HAVE_VALUE, reason="rule EP1 has not been applied yet")
def test_committed_value_record():
    d = json.loads(rule.VALUE_FILE.read_text())
    assert d["rule"] == "EP1" and d["state"] == "2^3P"
    assert d["all_checks_pass"] is (d["value"] is not None)
    if d["value"] is not None:
        assert d["u"] == pytest.approx(sum(d["u_terms"].values()), rel=1e-15)
        assert d["u_below_w3"] is (d["u"] < rule.W3_U)
        ra = d["RA"]
        assert ra["minus_w3"] == pytest.approx(d["value"] - d["w3_D1P_E4"]["value"], rel=1e-12)
        assert ra["reading"] == ("consistent" if abs(ra["minus_w3"]) <= ra["sum_u"] else "inconsistent")


@pytest.mark.slow
def test_orbit_orbit_q24_is_h5s_on_a_small_state():
    # check (2)'s premise: R3's orbit-orbit code and H5's bulk operators give the same Q24 on the same 2^3P state
    # and quadrature rule (a small basis and order, not a production size)
    sys.path.insert(0, str(ROOT / "helium" / "w2"))
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
    sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
    import orbit_orbit as oo_mod
    import table4_ops
    from states import solve_state
    st = solve_state("2^3P", 4)
    a = oo_mod.orbit_orbit(st, n=6)
    b = table4_ops.bulk_operators(st, n=6)
    assert abs(a["Q24_check"] - b["Q24"]) < 1e-12
    assert a["norm_quadrature"] == pytest.approx(b["norm_quadrature"], rel=1e-12)
