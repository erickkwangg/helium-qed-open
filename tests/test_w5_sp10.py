"""Tests of rule SP10 (helium/w5/sp10_shr_p_omega14.py, W5 run 57): S_HR of 2^3P from SP8's long-double row at the
next basis, Omega = 14, a third basis step.

The rule's arithmetic and checks are tested on made-up rows built from SP8's committed row and second pass (the
values there mean nothing; the identities are what is tested). The committed inputs (SP8's, SP9's, SP7's, SP4's and
SQ1's files) must pass checks 8 and 9 as they stand. Parts of SP10's row, once committed, are checked for their
range, arithmetic and host record; the row, its second pass and its value, once committed, are reproduced."""

import copy
import json
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sp10_shr_p_omega14 as s10  # noqa: E402
import sp4_shr_p as s4  # noqa: E402
import sp6_shr_p_ld as s6  # noqa: E402
import sp8_shr_p_omega12 as s8  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROW = s10.row_file().exists() and s10.checks_file().exists() and s10.VALUE_FILE.exists()
E14 = "-2.133164190778984231028"            # the Omega = 14 probe's energy (omega14_timing_probe_output.txt)
HOST = {"cpu": "made up", "platform": "made up", "numpy": "0", "python": "3", "commit": "0" * 40, "cpu_count": 4}


def test_rule_constants():
    assert s10.ROW == (14, 8, 1500) and s10.N_ROW == 1360 and s10.K_PARTS == 6
    assert s10.SP8_ROW == (12, 8, 1500) and s10.SP7_ROW == (10, 8, 1500)
    assert s10.OMEGA8_ROWS == ((8, 8, 1500), (8, 10, 1500)) and s10.OMEGA8_FACTOR == 2
    assert (s10.TOL_NORM, s10.TOL_C3, s10.TOL_C4, s10.TOL_D2, s10.TOL_SHARE) == (1e-6, 1e-3, 1e-5, 1e-4, 1e-2)
    assert s10.TOL_REPRO == 1e-12 and s10.TOL_ORTHO_TERM == 1e-6 and s10.MODEL_EPS == 1e-16
    assert s10.LIMITED_FRACTION == 0.5
    assert s6.NOISE_EPS_LD == 1e-16 and s6.NOISE_DRAWS == 3
    assert s10.part_file(0).name == "omega14_n8_chunk1500_part0of6.json"
    assert s10.row_file().name == "omega14_n8_chunk1500.json"


def test_six_parts_cover_the_order8_chunks():
    """The six parts of sp4.chunk_starts cover the 1,454 chunks of the order-8 rule once, 242 or 243 each."""
    n_points = 2180464                     # ea_prime.log_rule(8), as the probes print it
    C = -(-n_points // 1500)
    assert C == 1454
    ranges = [s4.chunk_starts(n_points, 1500, k, 6)[1] for k in range(6)]
    assert ranges[0][0] == 0 and ranges[-1][1] == C
    assert all(ranges[k][1] == ranges[k + 1][0] for k in range(5))
    assert sorted({hi - lo for lo, hi in ranges}) == [242, 243]


def test_host_info_records_where_a_part_ran():
    h = s10.host_info()
    assert set(h) == {"cpu", "platform", "numpy", "python", "commit", "cpu_count"}
    assert h["numpy"] and h["python"] and h["platform"]


def test_part_command_refuses_to_rerun_a_part(tmp_path, monkeypatch):
    """A part whose file exists is never rerun: the command stops before any computation."""
    f = s6.part_file(*s10.ROW, 0, 6, tmp_path / "parts")
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(s6, "run_part", lambda *a, **k: pytest.fail("run_part must not be called"))
    monkeypatch.setattr(sys, "argv", ["sp10", "part", "--part", "0", "--of", "6", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s10.main()
    assert f.read_text() == "{}\n"


def truncated_rule(n_keep=9000):
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


@pytest.fixture(scope="module")
def dry_run(tmp_path_factory):
    """The rule's four commands at Omega = 2 on a truncated order-4 rule (ROW monkeypatched to (2, 4, 1000)): six
    parts, `combine`, `checks` and `value`, into a scratch folder. The values mean nothing."""
    mp = pytest.MonkeyPatch()
    rule = truncated_rule()
    mp.setattr(ep, "log_rule", lambda n: rule)
    mp.setattr(s10, "ROW", (2, 4, 1000))
    d = tmp_path_factory.mktemp("sp10")
    for k in range(6):
        mp.setattr(sys, "argv", ["sp10", "part", "--part", str(k), "--of", "6", "--outdir", str(d)])
        s10.main()
    for what in ("combine", "checks", "value"):
        mp.setattr(sys, "argv", ["sp10", what, "--outdir", str(d)])
        s10.main()
    row = json.loads(s10.row_file(d).read_text())
    chk = json.loads(s10.checks_file(d).read_text())
    val = json.loads((d / s10.VALUE_FILE.name).read_text())
    hosts = s10.load_hosts(6, d / "parts")
    mp.undo()
    return d, row, chk, val, hosts


def test_dry_run_of_the_four_commands(dry_run):
    """The six parts carry a host record and make the row; the second pass repeats the row; `value` runs every check
    and gives no value here (N is not 1360), with the reading and its lines written."""
    d, row, chk, val, hosts = dry_run
    assert row["sp6_parts"]["of"] == 6 and row["sp6_parts"]["check"].startswith("parts 0..5 of 6")
    assert row["arithmetic"] == "longdouble" and row["noise_ld"] is True and len(row["noise_changes_both"]) == 3
    assert len(hosts) == 6 and all(set(h) == {"cpu", "platform", "numpy", "python", "commit", "cpu_count"} for h in hosts)
    assert abs(chk["both_smooth"] - row["forms"]["both"]["smooth"]) <= 1e-12 * abs(row["forms"]["both"]["smooth"])
    assert abs(chk["H_R"] - row["H_R"]) <= 1e-12 * abs(row["H_R"])
    assert chk["N"] == row["N"] and chk["E"] == row["E"] and chk["parts_check"].startswith("parts 0..5 of 6")
    assert val["rule"] == "SP10" and val["value"] is None
    assert set(val["checks"]) == {"1_parts", "2_norm", "3_second_pass_and_energy", "4_c3_c4", "5_d2_exact_ortho",
                                  "7_steps_fall", "8_sq1", "9_earlier_rules", "6_noise_asymmetry"}
    assert val["checks"]["1_parts"] is False and val["checks"]["8_sq1"] and val["checks"]["9_earlier_rules"]
    assert val["reading"] in ("rounding-limited", "basis step")
    out = (d / s10.OUTPUT_FILE.name).read_text()
    assert "no value" in out and "reading '" in out


def _committed():
    sp8_row = json.loads(s6.row_file(*s10.SP8_ROW, d=s10.SP8_ROWS).read_text())
    sp8_chk = json.loads(s8.checks_file(s10.SP8_ROWS).read_text())
    sp8_val = json.loads(s10.SP8_VALUE_FILE.read_text())
    sp9r = json.loads(s10.SP9_FILE.read_text())
    sp7 = json.loads(s10.SP7_FILE.read_text())
    sp7_row = json.loads(s6.row_file(*s10.SP7_ROW, d=s10.SP7_ROWS).read_text())
    sp4_rows = {k: json.loads(s4.row_file(*k, d=s10.SP4_ROWS).read_text()) for k in s10.OMEGA8_ROWS + (s10.SP7_ROW,)}
    sq1 = json.loads(s10.SQ1_FILE.read_text())
    return sp8_row, sp8_chk, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1


def test_committed_inputs_pass_checks_8_and_9():
    sp8_row, _, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1 = _committed()
    ok8, q = s10.sq1_check(sq1, sp4_rows)
    assert ok8 and q["correction"] == pytest.approx(8.999e-5, abs=1e-8)
    ok9, which = s10.earlier_check(sp8_row, sp8_val, sp9r, sp7, sp7_row)
    assert ok9 and which == {"SP8": True, "SP9": True, "SP7": True}
    assert sp9r["rho"] == pytest.approx(1.1489e-18, rel=1e-4)
    assert sp9r["model_scaled"] == pytest.approx(2.014e-7, rel=1e-3)


def _made_up(step=1.0e-5, noise=(1e-3, -2e-3, 5e-4), alpha=(1e-21, -2e-21), asym=0.0):
    """A made-up Omega = 14 row and second pass from SP8's committed ones: s_14 = s_12 + step, the energy of the
    Omega = 14 probe, six parts, the noise draws given."""
    sp8_row, sp8_chk, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1 = _committed()
    row = copy.deepcopy(sp8_row)
    row.update({"omega": 14, "N": 1360, "E": E14, "noise_changes_both": list(noise)})
    row["sp6_parts"] = dict(row["sp6_parts"], of=6, check="parts 0..5 of 6 cover chunks 0..1453 once", E_parts=E14,
                            N_parts=1360, seconds_parts=[1200] * 6, threads=["1"] * 6)
    row["forms"]["both"]["value"] = sp8_row["forms"]["both"]["value"] + step
    row["forms"]["both"]["asymmetry"] = asym
    chk = copy.deepcopy(sp8_chk)
    chk.update({"omega": 14, "N": 1360, "E": E14, "E_parts": E14, "N_parts": 1360,
                "parts_check": "parts 0..5 of 6 cover chunks 0..1453 once"})
    chk["alphas"] = dict(chk["alphas"], Af=alpha[0], Bf=alpha[1])
    m = chk["means"]
    chk["ortho_term"] = 0.5 * (abs(alpha[0]) * abs(m["Bf"]) + abs(alpha[1]) * abs(m["Af"]))
    return row, chk, sp8_row, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1, [dict(HOST) for _ in range(6)]


def test_rule_arithmetic_on_a_made_up_row():
    args = _made_up()
    row, chk, sp8_row, sp8_val, sp9r, sp7, sp7_row, sp4_rows, sq1, hosts = args
    res = s10.apply_rule(*args[:-1], hosts=hosts)
    assert all(res["checks"].values()) and len(res["checks"]) == 9
    s14, s12 = row["forms"]["both"]["value"], sp8_row["forms"]["both"]["value"]
    s10_ = sp7_row["forms"]["both"]["value"]
    corr = sq1["states"]["2^3P"]["correction"]
    assert res["value"] == s14 + corr
    d14, d12 = s14 - s12, s12 - s10_
    assert res["D14"] == d14 and res["D12"] == d12 and res["D12"] == sp8_val["D12"]
    r = abs(d14) / abs(d12)
    assert res["r"] == r and res["geometric_tail"] == abs(d14) * r / (1 - r)
    p = res["u_parts"]
    assert p["omega_term"] == max(2 * abs(d14), abs(d14) * r / (1 - r)) == 2 * abs(d14)
    assert p["order_term_sq1"] == sq1["states"]["2^3P"]["u_parts"]["order_term"]
    scale = sp9r["rho"] / (math.sqrt(2) * 1e-16)
    assert res["model_scale"] == scale and scale == pytest.approx(8.124e-3, rel=1e-3)
    assert p["rounding_14"] == 2e-3 * scale and res["bare_model"] == 2e-3
    assert p["rounding_12"] == sp9r["model_scaled"]
    om8 = max(abs(x) for k in s10.OMEGA8_ROWS for x in sp4_rows[k]["noise_changes_both"])
    assert p["omega8_rounding"] == 2 * om8
    assert p["ortho_term"] == chk["ortho_term"] and p["half_asymmetry"] == 0.0
    assert set(p) == {"omega_term", "order_term_sq1", "rounding_14", "rounding_12", "omega8_rounding", "ortho_term",
                      "half_asymmetry"}
    assert res["u"] == sum(p.values())
    # rounding 1.6e-5 against |D14| / 2 = 5e-6: rounding-limited
    assert res["reading"] == "rounding-limited"


def test_geometric_tail_sets_the_omega_term_when_the_steps_fall_slowly():
    d12 = _committed()[2]["D12"]
    args = _made_up(step=-0.8 * d12)
    res = s10.apply_rule(*args[:-1], hosts=args[-1])
    assert res["value"] is not None
    r = res["r"]
    assert r == pytest.approx(0.8, rel=1e-9)
    assert res["u_parts"]["omega_term"] == res["geometric_tail"] == abs(res["D14"]) * r / (1 - r)


def test_reading_lines():
    assert s10.reading(1e-5, 2e-5) == "rounding-limited"       # exactly at |D14| / 2
    assert s10.reading(0.99e-5, 2e-5) == "basis step"
    assert s10.reading(1e-5, -1e-5) == "rounding-limited"
    args = _made_up(noise=(1e-5, -2e-5, 5e-6))                  # rounding 1.6e-7 against |D14| / 2 = 5e-6
    res = s10.apply_rule(*args[:-1], hosts=args[-1])
    assert res["reading"] == "basis step" and res["value"] is not None


def _breakers():
    def b(f):
        return f

    def row_(fn):
        return lambda a: fn(a[0]) or a

    def chk_(fn):
        return lambda a: fn(a[1]) or a

    def setp(d, k, v):
        d[k] = v

    return [
        ("1_parts", row_(lambda r: setp(r, "N", 910))),
        ("1_parts", row_(lambda r: setp(r["sp6_parts"], "of", 4))),
        ("1_parts", row_(lambda r: setp(r, "arithmetic", "double"))),
        ("1_parts", row_(lambda r: setp(r, "noise_ld", False))),
        ("1_parts", row_(lambda r: setp(r, "omega", 12))),
        ("1_parts", chk_(lambda c: setp(c, "E", "-2.1"))),
        ("1_parts", chk_(lambda c: setp(c, "mantissa_bits", [53]))),
        ("1_parts", b(lambda a: a[:-1] + [a[-1][:5]])),
        ("1_parts", b(lambda a: a[:-1] + [a[-1][:5] + [None]])),
        ("1_parts", b(lambda a: a[:-1] + [None])),
        ("2_norm", row_(lambda r: setp(r, "norm_ratio", 1 + 2e-6))),
        ("3_second_pass_and_energy", chk_(lambda c: setp(c, "both_smooth", c["both_smooth"] * (1 + 1e-11)))),
        ("3_second_pass_and_energy", chk_(lambda c: setp(c, "H_R", c["H_R"] * (1 + 1e-11)))),
        ("3_second_pass_and_energy", b(lambda a: [setp(a[0], "E", a[2]["E"]), setp(a[0]["sp6_parts"], "E_parts", a[2]["E"]),
                                                  a[1].update(E=a[2]["E"], E_parts=a[2]["E"])] and a)),
        ("4_c3_c4", row_(lambda r: setp(r, "checkC3_rel", 2e-3))),
        ("4_c3_c4", row_(lambda r: setp(r, "checkC4_lap_rel", -2e-5))),
        ("5_d2_exact_ortho", chk_(lambda c: setp(c, "checkD2_exact_dev", 2e-4 * c["checkD2_exact_scale"]))),
        ("5_d2_exact_ortho", chk_(lambda c: setp(c, "ortho_term", 2e-6))),
        ("6_noise_asymmetry", row_(lambda r: setp(r, "noise_changes_both", [3.0, 0.0, 0.0]))),
        ("6_noise_asymmetry", row_(lambda r: setp(r["forms"]["both"], "asymmetry", 4.0))),
        ("7_steps_fall", row_(lambda r: setp(r["forms"]["both"], "value", r["forms"]["both"]["value"] - 1.1e-5 + 5e-5))),
        ("8_sq1", b(lambda a: [setp(a[8]["states"]["2^3P"], "correction", 1e-4)] and a)),
        ("8_sq1", b(lambda a: [setp(a[8], "all_guards_pass", False)] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[3], "value", 190.0)] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[3]["checks"], "2_norm", False)] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[3], "D12", a[3]["D12"] * 1.001)] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[4], "reading", "C")] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[4], "rho", a[4]["components"]["Af"]["rms_rel"])] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[4], "model_scaled", a[4]["model_scaled"] * 1.01)] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[4]["checks"], "6_components", False)] and a)),
        ("9_earlier_rules", b(lambda a: [setp(a[5], "s_LD", a[5]["s_LD"] + 1e-9)] and a)),
        ("9_earlier_rules", b(lambda a: [a[5]["checks"].pop("9_same_as_sp6", None) or a[5]["checks"].popitem()] and a)),
    ]


@pytest.mark.parametrize("check,breaker", _breakers())
def test_rule_gives_no_value_when_a_check_fails(check, breaker):
    args = breaker(list(_made_up()))
    res = s10.apply_rule(*args[:-1], hosts=args[-1])
    assert res["value"] is None
    assert res["checks"][check] is False
    if check not in ("8_sq1", "9_earlier_rules"):
        assert [k for k, v in res["checks"].items() if not v] == [check]


def test_missing_inputs_give_no_value(tmp_path):
    args = _made_up()
    for i in range(2):
        a = list(args)
        a[i] = None
        assert s10.apply_rule(*a[:-1], hosts=a[-1])["checks"] == {"row_present": False}
    for i in range(2, 9):
        a = list(args)
        a[i] = None
        assert s10.apply_rule(*a[:-1], hosts=a[-1])["checks"] == {"inputs_present": False}
    res, lines = s10.value(rows_dir=tmp_path, value_file=tmp_path / "v.json", output_file=tmp_path / "o.txt")
    assert res["value"] is None and res["rule"] == "SP10" and "row_present" in res["checks"]
    assert (tmp_path / "v.json").exists() and (tmp_path / "o.txt").exists()


def _committed_parts():
    return sorted(s10.PARTS_DIR.glob("omega14_n8_chunk1500_part*of6.json")) if s10.PARTS_DIR.exists() else []


@pytest.mark.skipif(not _committed_parts(), reason="no part of SP10's row is committed yet")
def test_committed_parts():
    """Each committed part is one of the six parts of (14, 8, 1500): its chunk range, N, energy, long double with a
    64-bit mantissa, one thread, and a host record with the commit it ran at."""
    n_points = 2180464                     # ea_prime.log_rule(8), as the probes print it
    seen = set()
    E = None
    for f in _committed_parts():
        p = json.loads(f.read_text())
        k = p["part"]
        assert f.name == s10.part_file(k).name and k not in seen
        seen.add(k)
        assert (p["omega"], p["quadrature_n"], p["chunk"], p["of"]) == (14, 8, 1500, 6)
        assert p["N"] == 1360 and p["n_points"] == n_points and p["n_chunks"] == 1454
        assert tuple(p["chunk_range"]) == s4.chunk_starts(n_points, 1500, k, 6)[1]
        assert p["arithmetic"] == "longdouble" and p["longdouble_mantissa_bits"] == 64 and p["threads"] == "1"
        assert set(p["host"]) == {"cpu", "platform", "numpy", "python", "commit", "cpu_count"}
        assert p["host"]["commit"] and len(p["host"]["commit"]) == 40
        assert len(p["vectors"]["b"][0]) == 1360
        E = E or p["E"]
        assert p["E"] == E
    assert E == E14


@pytest.mark.skipif(not HAVE_ROW, reason="SP10's row, second pass or value is not committed yet")
def test_committed_value_reproduced(tmp_path):
    res, lines = s10.value(write=False)
    stored = json.loads(s10.VALUE_FILE.read_text())
    assert json.loads(json.dumps(res, default=str)) == stored
    assert s10.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
