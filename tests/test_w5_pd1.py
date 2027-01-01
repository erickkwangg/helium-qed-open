"""Task W5, run 88: rule PD1 (helium/w5/pd1_do_rows_p.py), run 87's tool do_transformed_p.py applied to the 3D^o
(Q_B) and 1D^o (Q_C) spin rows of 2^3P by PT1's transformed sum. Estimates; the tests check the code and the
committed files, not the physics of the values."""

import copy
import hashlib
import json
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pd1_do_rows_p as rule  # noqa: E402

ROWS = sorted((W5 / "pd1_rows").glob("pd1_O*_D*_n*.json"))
HAVE_ROWS = len(ROWS) == len(rule.PRODUCTION)
HAVE_VALUE = rule.VALUE_FILE.exists() and rule.OUTPUT_FILE.exists()
IN_USE = {"3Do": {"value": -0.0010590561579958309, "u": 5.7104379759004775e-05},
          "1Do": {"value": -0.000198981406, "u": 1.42e-05}}

# made-up rows: transformed and plain rows per (Omega, Omega_D, order); the diagonal forms fall with Omega_D
VALS = {"3Do": {(10, 4, 8): -0.001066, (10, 5, 8): -0.001086, (10, 6, 8): -0.001095, (8, 6, 8): -0.0010949,
                (6, 4, 8): -0.0010663, (6, 4, 10): -0.00106629},
        "1Do": {(10, 4, 8): -0.0002108, (10, 5, 8): -0.0002110, (10, 6, 8): -0.0002111,
                (8, 6, 8): -0.00021105, (6, 4, 8): -0.000210783, (6, 4, 10): -0.000210783}}
PLAIN = {"3Do": {(10, 4, 8): -0.000965, (10, 5, 8): -0.000990, (10, 6, 8): -0.001009},
         "1Do": {(10, 4, 8): -0.000189, (10, 5, 8): -0.000193, (10, 6, 8): -0.000196}}
DIAG = {(10, 4, 8): -0.0039, (10, 5, 8): -0.0040, (10, 6, 8): -0.0041, (8, 6, 8): -0.0041, (6, 4, 8): -0.0039,
        (6, 4, 10): -0.0039}


def _row(key, production=True):
    rows, forms = {}, {}
    for lb in rule.LABELS:
        v = VALS[lb][key]
        vp = PLAIN[lb].get(key, v + 1e-4)
        rows[lb] = {"row": v, "row_plain": vp, "row_noise": v + 1e-13, "asymmetry": 0.0, "QQ": DIAG[key],
                    "QpQp": 2 * DIAG[key], "QQ_plain": DIAG[key] + 1e-4, "QpQp_plain": 2 * DIAG[key] + 1e-4,
                    "reference_plain_dev": None if production else 1e-17}
        forms[lb] = {"checkB_dev": 1e-16, "checkB_scale": 1.0, "checkC_rel": 1e-6, "checkD_sg_dev": 1e-6,
                     "checkD_T_rel": 1e-5, "T": [[v, 0.0], [0.0, 2 * v]], "T_plain": [[vp, 0.0], [0.0, 2 * vp]]}
    d = {"state": "2^3P", "rows_label": "3Do (Q_B), 1Do (Q_C)", "omega": key[0], "omega_d": key[1],
         "quadrature_n": key[2], "chunk": rule.CHUNK, "noise_eps": rule.NOISE_EPS, "check_b": True,
         "y_default": True, "norm_ratio": 1 - 9e-9, "checkA_rel": 1e-16, "rows": rows, "forms": forms}
    if production:
        d.update(rule="PD1", quadrature_rule="log")
    else:
        d.update(rule="log", sha256="x" * 64, sha256_expected="x" * 64)
    return d


def _made_up():
    return {k: _row(k, production=k in rule.PRODUCTION) for k in rule.ALL}


def test_production_and_known_sets():
    assert rule.PRODUCTION == ((10, 4, 8), (10, 5, 8), (10, 6, 8))
    assert set(rule.KNOWN) == {(8, 6, 8), (6, 4, 8), (6, 4, 10)}
    assert rule.VALUE_ROW == rule.SEQUENCE[-1] == rule.STATE_PAIR[1]
    assert set(rule.STATE_PAIR) | set(rule.ORDER_PAIR) | set(rule.SEQUENCE) == set(rule.ALL)
    assert rule.P_LIMIT == pytest.approx(math.log(1.2) / math.log(1.25), rel=1e-15)
    assert rule.IN_USE == {"3Do": "PS7", "1Do": "PS1"}


def test_known_rows_are_run_87s_committed_trials():
    for k, h in rule.KNOWN.items():
        f = rule.known_file(k)
        assert f.parent.name == "do_trials" and f.exists()
        assert hashlib.sha256(f.read_bytes()).hexdigest() == h
        d = json.loads(f.read_text())
        assert (d["omega"], d["omega_d"], d["quadrature_n"]) == k and d["rule"] == "log"
        for lb in rule.LABELS:
            assert d["rows"][lb]["reference_file"].startswith("ps1_rows/")


def test_in_use_rows_are_ps7s_and_ps1s():
    iu = rule.in_use_rows()
    d7 = json.loads((W5 / "ps7_value.json").read_text())
    d1 = json.loads((W5 / "ps1_value.json").read_text())
    assert iu["3Do"] == {"value": d7["value"], "u": d7["u"]} and d7["rule"] == "PS7"
    assert iu["1Do"] == {"value": d1["rows"]["1Do"]["value"], "u": d1["rows"]["1Do"]["u"]} and d1["rule"] == "PS1"


def test_dry_run_value_and_u():
    data, text = rule.apply_rule(_made_up(), IN_USE)
    assert all(p for p, _ in data["checks"].values()), data["checks"]
    for lb in rule.LABELS:
        res, v = data["result"][lb], VALS[lb]
        d5, d6 = v[(10, 5, 8)] - v[(10, 4, 8)], v[(10, 6, 8)] - v[(10, 5, 8)]
        assert res["value"] == v[(10, 6, 8)]
        assert res["D5"] == pytest.approx(d5, rel=1e-9) and res["D6"] == pytest.approx(d6, rel=1e-9)
        rho = abs(d6 / d5)
        p = res["p"]
        assert (6**-p - 5**-p) / (5**-p - 4**-p) == pytest.approx(rho, rel=1e-9)
        power = abs(d6 / (6**-p - 5**-p)) * 6**-p
        basis = max(2 * abs(d6), abs(d6) * rho / (1 - rho), power)
        state = 4 * abs(v[(10, 6, 8)] - v[(8, 6, 8)])
        quad = 2 * abs(v[(6, 4, 10)] - v[(6, 4, 8)])
        assert res["u_parts"]["basis"] == pytest.approx(basis, rel=1e-9)
        assert res["u_parts"]["state"] == pytest.approx(state, rel=1e-9)
        assert res["u_parts"]["quadrature"] == pytest.approx(quad, rel=1e-6, abs=1e-18)
        assert res["u_parts"]["noise"] == pytest.approx(1e-13, rel=1e-2)
        assert res["u"] == pytest.approx(basis + state + quad + 1e-13, rel=1e-9)
        assert res["RA"] == "consistent" and res["u_below_in_use"]
        assert res["in_use_rule"] == rule.IN_USE[lb]
        assert f"=> {lb}: value" in text and f"a later rule may put PD1's {lb} row in use" in text
    # 3D^o: D5 -2e-5, D6 -9e-6 (rho 0.45); the basis term is twice |D6| here
    assert data["result"]["3Do"]["u_parts"]["basis"] == pytest.approx(1.8e-5, rel=1e-9)


@pytest.mark.parametrize("what", ["(0)", "(1)", "(2)", "(3)", "(4)", "(5)", "(6)"])
def test_each_global_check_fails_alone(what):
    rows = _made_up()
    k, kk = (10, 5, 8), (8, 6, 8)
    if what == "(0)":
        rows[kk]["sha256"] = "y" * 64
    elif what == "(1)":
        rows[k]["norm_ratio"] = 1 + 2e-6
    elif what == "(2)":
        rows[kk]["checkA_rel"] = 2e-12
    elif what == "(3)":
        rows[k]["forms"]["1Do"]["checkB_dev"] = 2e-10
    elif what == "(4)":
        rows[(6, 4, 10)]["forms"]["3Do"]["checkC_rel"] = 2e-4       # over order 10's limit, under order 8's
    elif what == "(5)":
        rows[k]["forms"]["1Do"]["checkD_T_rel"] = 2e-3
    elif what == "(6)":
        rows[(6, 4, 8)]["rows"]["3Do"]["reference_plain_dev"] = 2e-12
    data, text = rule.apply_rule(rows, IN_USE)
    failed = [n for n, (p, _) in data["checks"].items() if not p]
    assert len(failed) == 1 and failed[0].startswith(what), failed
    for lb in rule.LABELS:
        assert data["result"][lb]["value"] is None and data["result"][lb]["RA"] is None
        assert not data["result"][lb]["u_below_in_use"]
        assert f"=> {lb}: no value" in text


def test_check_c_order_8_limit_and_missing_check_e():
    rows = _made_up()
    rows[(10, 6, 8)]["forms"]["3Do"]["checkC_rel"] = 2e-4          # order 8: inside 1e-3
    data, _ = rule.apply_rule(rows, IN_USE)
    assert data["checks"]["(4) check C"][0]
    rows[(10, 6, 8)]["forms"]["3Do"]["checkC_rel"] = 2e-3
    data, _ = rule.apply_rule(rows, IN_USE)
    assert not data["checks"]["(4) check C"][0]
    rows = _made_up()
    rows[(6, 4, 10)]["rows"]["1Do"]["reference_plain_dev"] = None   # a known row without a committed PS1 row
    data, _ = rule.apply_rule(rows, IN_USE)
    assert not data["checks"]["(6) check E"][0]


def test_row_checks_fail_for_one_row_only():
    # (7): a positive diagonal form in a known row
    rows = _made_up()
    rows[(6, 4, 8)]["rows"]["1Do"]["QQ"] = 1e-4
    data, _ = rule.apply_rule(rows, IN_USE)
    assert data["result"]["1Do"]["value"] is None and not data["checks"]["1Do (7) diagonal forms, rho < 1"][0]
    assert data["result"]["3Do"]["value"] is not None
    # (7): a diagonal form that rises with Omega_D at Omega = 10
    rows = _made_up()
    rows[(10, 6, 8)]["rows"]["3Do"]["QpQp_plain"] = rows[(10, 5, 8)]["rows"]["3Do"]["QpQp_plain"] + 1e-9
    data, _ = rule.apply_rule(rows, IN_USE)
    assert data["result"]["3Do"]["value"] is None and data["result"]["1Do"]["value"] is not None
    # ... but a rise within the tolerance (1e-10 of the size) passes
    rows = _made_up()
    q = rows[(10, 5, 8)]["rows"]["3Do"]["QpQp_plain"]
    rows[(10, 6, 8)]["rows"]["3Do"]["QpQp_plain"] = q + 0.5e-10 * abs(q)
    data, _ = rule.apply_rule(rows, IN_USE)
    assert data["result"]["3Do"]["value"] is not None
    # (8): the transformation does not help (a transformed step larger than the plain one)
    rows = _made_up()
    for k, x in ((10, 4, 8), -0.00104), ((10, 5, 8), -0.00108), ((10, 6, 8), -0.00110):
        rows[k]["rows"]["3Do"]["row"] = x
        rows[k]["rows"]["3Do"]["row_noise"] = x
    data, _ = rule.apply_rule(rows, IN_USE)
    assert data["result"]["3Do"]["value"] is None and not data["checks"]["3Do (8) helps, noise small"][0]
    # (8): the noise term over 1 % of |value|
    rows = _made_up()
    rows[(10, 6, 8)]["rows"]["1Do"]["row_noise"] += 3e-6
    data, _ = rule.apply_rule(rows, IN_USE)
    assert data["result"]["1Do"]["value"] is None and data["result"]["3Do"]["value"] is not None


def test_no_power_law_gives_no_value_for_that_row():
    rows = _made_up()
    v5 = VALS["1Do"][(10, 5, 8)]
    rows[(10, 6, 8)]["rows"]["1Do"]["row"] = v5 - 0.85 * 2e-7     # rho 0.85 >= P_LIMIT
    rows[(10, 6, 8)]["rows"]["1Do"]["row_noise"] = rows[(10, 6, 8)]["rows"]["1Do"]["row"]
    data, text = rule.apply_rule(rows, IN_USE)
    assert data["result"]["1Do"]["value"] is None and data["result"]["1Do"]["u_parts"]["basis"] is None
    assert data["result"]["3Do"]["value"] is not None and "=> 1Do: no value" in text


def test_oscillating_steps_have_no_power_tail():
    rows = _made_up()
    v5 = VALS["3Do"][(10, 5, 8)]
    rows[(10, 6, 8)]["rows"]["3Do"]["row"] = rows[(10, 6, 8)]["rows"]["3Do"]["row_noise"] = v5 + 5e-6
    data, _ = rule.apply_rule(rows, IN_USE)
    res = data["result"]["3Do"]
    assert res["power_tail"] is None and res["p"] is None
    rho = 5e-6 / 2e-5
    assert res["u_parts"]["basis"] == pytest.approx(max(1e-5, 5e-6 * rho / (1 - rho)), rel=1e-6)


def test_ra_and_use_clause_decide_separately():
    far = {"3Do": {"value": -0.0009, "u": 1e-7}, "1Do": {"value": -0.0002111, "u": 1e-9}}
    data, text = rule.apply_rule(_made_up(), far)
    r3, r1 = data["result"]["3Do"], data["result"]["1Do"]
    assert r3["value"] is not None and r3["RA"] == "inconsistent" and not r3["u_below_in_use"]
    assert r1["value"] is not None and not r1["u_below_in_use"]
    assert "PS7's row stays in use" in text and "PS1's row stays in use" in text
    assert r3["minus_in_use"] == VALS["3Do"][(10, 6, 8)] - (-0.0009)


def test_rb_reads_the_unit_forms():
    data, _ = rule.apply_rule(_made_up(), IN_USE)
    rb = data["result"]["3Do"]["RB_unit_steps"]
    v = VALS["3Do"]
    assert rb["T(N,N) transformed"] == [v[(10, 5, 8)] - v[(10, 4, 8)], v[(10, 6, 8)] - v[(10, 5, 8)]]
    assert rb["T(E,E) transformed"][1] == pytest.approx(2 * (v[(10, 6, 8)] - v[(10, 5, 8)]), rel=1e-12)
    assert rb["T(N,E) plain"] == [0.0, 0.0]


def test_load_rows(tmp_path):
    prod, trials = tmp_path / "rows", tmp_path / "trials"
    prod.mkdir()
    trials.mkdir()
    rows = _made_up()
    hashes = {}
    for k, d in rows.items():
        if k in rule.PRODUCTION:
            (prod / rule.row_file(k).name).write_text(json.dumps(d))
        else:
            d = {x: y for x, y in d.items() if not x.startswith("sha256")}
            raw = json.dumps(d).encode()
            (trials / rule.known_file(k).name).write_bytes(raw)
            hashes[k] = hashlib.sha256(raw).hexdigest()
    got = rule.load_rows(prod, trials, hashes)
    assert set(got) == set(rule.ALL)
    data, _ = rule.apply_rule(got, IN_USE)
    assert data["checks"]["(0) rows"][0]
    # a known row edited after its hash was recorded: check (0) fails
    bad = dict(hashes)
    bad[(8, 6, 8)] = "0" * 64
    data, _ = rule.apply_rule(rule.load_rows(prod, trials, bad), IN_USE)
    assert not data["checks"]["(0) rows"][0] and data["result"]["3Do"]["value"] is None
    # a production row with other settings, or from another rule, or missing
    good = json.loads((prod / rule.row_file((10, 5, 8)).name).read_text())
    for change in ({"chunk": 1000}, {"rule": "PQ2"}, {"quadrature_rule": "gauss"}, {"omega_d": 6},
                   {"y_default": False}):
        (prod / rule.row_file((10, 5, 8)).name).write_text(json.dumps(dict(good, **change)))
        with pytest.raises(SystemExit):
            rule.load_rows(prod, trials, hashes)
    (prod / rule.row_file((10, 5, 8)).name).unlink()
    with pytest.raises(SystemExit):
        rule.load_rows(prod, trials, hashes)


def test_run_row_refuses_other_sizes_and_existing_files(tmp_path):
    for key in ((10, 7, 8), (8, 6, 8), (6, 4, 8), (10, 6, 10)):
        with pytest.raises(SystemExit):
            rule.run_row(*key, out=str(tmp_path / "x.json"))
    f = tmp_path / "exists.json"
    f.write_text("{}")
    with pytest.raises(SystemExit):
        rule.run_row(10, 6, 8, out=str(f))
    assert f.read_text() == "{}"


@pytest.mark.skipif(not HAVE_ROWS, reason="PD1's production rows are not committed yet")
def test_committed_rows_are_the_production_rows():
    rows = rule.load_rows()
    for k in rule.PRODUCTION:
        d = rows[k]
        assert d["N_d"] == len(rule.do.ps.d_basis(k[1])) and d["N"] == 572
        for lb in rule.LABELS:
            assert d["rows"][lb]["reference_file"] is None


@pytest.mark.skipif(not (HAVE_ROWS and HAVE_VALUE), reason="rule PD1 has not been applied yet")
def test_committed_value_is_the_rule_applied_to_the_committed_rows():
    data, text = rule.apply_rule(rule.load_rows())
    assert json.loads(rule.VALUE_FILE.read_text()) == json.loads(json.dumps(data))
    assert rule.OUTPUT_FILE.read_text() == text
