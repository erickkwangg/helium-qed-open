"""Tests of rule SP11 (helium/w5/sp11_shr_p_chunk14.py, W5 run 59): SP10's Omega = 14 row of S_HR(2^3P) again with
the chunk size 1000 instead of 1500, which measures the rounding of that row (a measurement, no value).

The rule's commands are run at Omega = 2 on a truncated order-4 rule (monkeypatched, as tests/test_w5_sp10.py does).
The measurement, the reading and the checks are tested on made-up rows built from SP10's committed row (the values
there mean nothing; the identities are what is tested). The committed inputs (SP10's row and value file, SP8's row)
must pass check 5 as they stand. Parts of SP11's row, once committed, are checked for their range, arithmetic and
host record; the row and the reading, once committed, are reproduced."""

import copy
import json
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sp11_shr_p_chunk14 as s11  # noqa: E402
import sp10_shr_p_omega14 as s10  # noqa: E402
import sp4_shr_p as s4  # noqa: E402
import sp6_shr_p_ld as s6  # noqa: E402
import ea_prime as ep  # noqa: E402

HAVE_ROW = s11.row_file().exists() and s11.READING_FILE.exists()
E14 = "-2.133164190778984231028"            # SP10's row's energy (sp10_value_output.txt, NOTES 67c)
HOST = {"cpu": "made up", "platform": "made up", "numpy": "0", "python": "3", "commit": "0" * 40, "cpu_count": 4,
        "openblas_kernel": "made up", "numpy_cpu_features": [], "openblas_coretype_env": None}
HOST_KEYS = set(HOST)


def test_rule_constants():
    assert s11.ROW == (14, 8, 1000) and s11.SP10_ROW == s10.ROW == (14, 8, 1500) and s11.SP8_ROW == (12, 8, 1500)
    assert s11.N_ROW == 1360 and s11.K_PARTS == 6
    assert (s11.A_FRACTION, s11.B_FRACTION) == (0.1, 0.5) and s11.MODEL_EPS == 1e-16
    assert (s11.TOL_NORM, s11.TOL_H, s11.TOL_C3, s11.TOL_C4) == (1e-6, 1e-9, 1e-3, 1e-5)
    assert s11.part_file(0).name == "omega14_n8_chunk1000_part0of6.json"
    assert s11.row_file().name == "omega14_n8_chunk1000.json" and s11.ROWS_DIR.name == "sp11_rows"
    assert s11.SP10_CHECKS == tuple(json.loads(s10.VALUE_FILE.read_text())["checks"])


def test_six_parts_cover_the_chunk1000_chunks():
    """The six parts of sp4.chunk_starts cover the 2,181 chunks of 1000 points of the order-8 rule once, 363 or 364
    each."""
    n_points = 2180464                     # ea_prime.log_rule(8), as the probes print it
    C = -(-n_points // 1000)
    assert C == 2181
    ranges = [s4.chunk_starts(n_points, 1000, k, 6)[1] for k in range(6)]
    assert ranges[0][0] == 0 and ranges[-1][1] == C
    assert all(ranges[k][1] == ranges[k + 1][0] for k in range(5))
    assert sorted({hi - lo for lo, hi in ranges}) == [363, 364]


def test_host_info_adds_the_kernels_to_sp10s_record():
    h = s11.host_info()
    assert set(h) == HOST_KEYS
    assert set(s10.host_info()) <= set(h)
    assert h["numpy"] and h["python"] and h["platform"]
    assert h["numpy_cpu_features"] is None or isinstance(h["numpy_cpu_features"], list)


def test_part_command_refuses_to_rerun_a_part(tmp_path, monkeypatch):
    """A part whose file exists is never rerun: the command stops before any computation."""
    f = s6.part_file(*s11.ROW, 0, 6, tmp_path / "parts")
    f.parent.mkdir(parents=True)
    f.write_text("{}\n")
    monkeypatch.setattr(s6, "run_part", lambda *a, **k: pytest.fail("run_part must not be called"))
    monkeypatch.setattr(sys, "argv", ["sp11", "part", "--part", "0", "--of", "6", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never rerun"):
        s11.main()
    assert f.read_text() == "{}\n"


def truncated_rule(n_keep=9000):
    r1, r2, r12, w = ep.log_rule(4)
    return r1[:n_keep], r2[:n_keep], r12[:n_keep], w[:n_keep]


@pytest.fixture(scope="module")
def dry_run(tmp_path_factory):
    """The rule's three commands at Omega = 2 on a truncated order-4 rule (ROW monkeypatched to (2, 4, 1000)): six
    parts, `combine` and `reading`, into a scratch folder. The values mean nothing."""
    mp = pytest.MonkeyPatch()
    rule = truncated_rule()
    mp.setattr(ep, "log_rule", lambda n: rule)
    mp.setattr(s11, "ROW", (2, 4, 1000))
    d = tmp_path_factory.mktemp("sp11")
    for k in range(6):
        mp.setattr(sys, "argv", ["sp11", "part", "--part", str(k), "--of", "6", "--outdir", str(d)])
        s11.main()
    for what in ("combine", "reading"):
        mp.setattr(sys, "argv", ["sp11", what, "--outdir", str(d)])
        s11.main()
    row = json.loads(s11.row_file(d).read_text())
    rd = json.loads((d / s11.READING_FILE.name).read_text())
    hosts = s11.load_hosts(6, d / "parts")
    out = (d / s11.OUTPUT_FILE.name).read_text()
    mp.undo()
    return d, row, rd, hosts, out


def test_dry_run_of_the_three_commands(dry_run):
    """The six parts carry the host record and make the row; `reading` runs every check and gives no reading here
    (the row is not SP10's basis), with its lines written."""
    d, row, rd, hosts, out = dry_run
    assert row["sp6_parts"]["of"] == 6 and row["sp6_parts"]["check"].startswith("parts 0..5 of 6")
    assert row["arithmetic"] == "longdouble" and row["noise_ld"] is True and len(row["noise_changes_both"]) == 3
    assert (row["omega"], row["quadrature_n"], row["chunk"]) == (2, 4, 1000)
    assert len(hosts) == 6 and all(set(h) == HOST_KEYS for h in hosts)
    assert rd["rule"] == "SP11" and rd["reading"] is None
    assert set(rd["checks"]) == {"1_parts", "2_norm", "3_same_state_and_points", "4_c3_c4", "5_sp10", "6_components"}
    assert rd["checks"]["1_parts"] is False and rd["checks"]["5_sp10"] is True
    assert rd["checks"]["6_components"] is False and rd["components"]["size_mismatch"] is True
    assert "no reading" in out and "CPUs of the parts" in out


def _sp10():
    sp10_row = json.loads(s6.row_file(*s11.SP10_ROW, d=s11.SP10_ROWS).read_text())
    sp10_val = json.loads(s11.SP10_VALUE_FILE.read_text())
    sp8_row = json.loads(s6.row_file(*s11.SP8_ROW, d=s11.SP8_ROWS).read_text())
    return sp10_row, sp10_val, sp8_row


def _made_up(delta=1e-6, rho=1e-18):
    """SP10's committed row relabelled as a chunk-1000 row with its "both" value moved by delta, a made-up component
    comparison and made-up host records (not real values)."""
    sp10_row, sp10_val, sp8_row = _sp10()
    row = copy.deepcopy(sp10_row)
    row["chunk"] = 1000
    row["forms"]["both"]["value"] += delta
    row["sp6_parts"]["check"] = "parts 0..5 of 6 cover chunks 0..2180 once"
    comp = {"Af": {"n": 1360, "nonzero": True, "rms_rel": rho, "max_rel": 10 * rho, "n_differ": 1300},
            "Bf": {"n": 1360, "nonzero": True, "rms_rel": rho / 2, "max_rel": 5 * rho, "n_differ": 1300},
            "basis_vectors": {"n_differ": 17000, "n": 17680}, "mantissa_bits": [64], "arithmetic": ["longdouble"]}
    return row, sp10_row, sp10_val, sp8_row, comp, [dict(HOST) for _ in range(6)]


def test_committed_sp10_inputs_are_as_stated():
    sp10_row, sp10_val, sp8_row = _sp10()
    assert sp10_val["rule"] == "SP10" and sp10_val["value"] is None and sp10_val["checks"]["7_steps_fall"] is False
    assert sp10_val["reading"] == "rounding-limited"
    assert sp10_val["D14"] == pytest.approx(-4.272e-5, abs=1e-8)
    assert sp10_val["u_parts"]["rounding_14"] == pytest.approx(1.02e-3, rel=1e-2)
    assert sp10_row["E"] == E14 and sp10_row["N"] == 1360


@pytest.mark.parametrize("delta,want", [(1e-6, "A"), (-4.2e-6, "A"), (3e-5, "B"), (-2.2e-5, "B"), (1e-5, "C"),
                                        (-5e-6, "C")])
def test_reading_on_made_up_rows(delta, want):
    row, sp10_row, sp10_val, sp8_row, comp, hosts = _made_up(delta=delta)
    res = s11.apply_rule(row, sp10_row, sp10_val, sp8_row, comp, hosts=hosts)
    assert all(res["checks"].values()) and len(res["checks"]) == 6, res["checks"]
    assert res["reading"] == want
    assert res["delta"] == row["forms"]["both"]["value"] - sp10_row["forms"]["both"]["value"]
    assert res["R"] == abs(res["delta"]) and res["D14"] == sp10_val["D14"]
    bare = max(abs(x) for x in sp10_row["noise_changes_both"])
    assert res["sp10_bare_model"] == bare and res["sp10_rounding_term"] == sp10_val["u_parts"]["rounding_14"]
    assert res["sp10_term_over_R"] == pytest.approx(sp10_val["u_parts"]["rounding_14"] / abs(delta), rel=1e-6)
    assert res["model_scaled"] == pytest.approx(bare * 1e-18 / (math.sqrt(2) * 1e-16), rel=1e-15)
    assert res["line_A"] == 0.1 * abs(sp10_val["D14"]) and res["line_B"] == 0.5 * abs(sp10_val["D14"])


def test_classify_lines():
    d14 = -4.272e-5
    assert s11.classify(0.1 * abs(d14), d14) == "A"
    assert s11.classify(0.5 * abs(d14), d14) == "B"
    assert s11.classify(0.3 * abs(d14), d14) == "C"
    assert set(s11.READINGS) == {"A", "B", "C"}


def _breakers():
    return {
        "1_parts": [lambda r, s, v, e, c, h: r.update(N=1359), lambda r, s, v, e, c, h: r.update(chunk=1500),
                    lambda r, s, v, e, c, h: r.update(omega=12), lambda r, s, v, e, c, h: r.pop("noise_ld"),
                    lambda r, s, v, e, c, h: r.update(arithmetic="double"),
                    lambda r, s, v, e, c, h: r["sp6_parts"].update(of=4),
                    lambda r, s, v, e, c, h: r["sp6_parts"].update(
                        check="the parts do not cover the 2181 chunks once, in order"),     # sp4.parts_check's words
                    lambda r, s, v, e, c, h: (r.update(E="-2.133164190777730619000"),
                                              r["sp6_parts"].update(E_parts=r["E"])),
                    lambda r, s, v, e, c, h: h.pop(), lambda r, s, v, e, c, h: h.__setitem__(2, {})],
        "2_norm": [lambda r, s, v, e, c, h: r.update(norm_ratio=1 + 2e-6)],
        "3_same_state_and_points": [lambda r, s, v, e, c, h: r.update(H_R=r["H_R"] * (1 + 2e-9)),
                                    lambda r, s, v, e, c, h: r.update(H_R_prime=r["H_R_prime"] * (1 - 2e-9))],
        "4_c3_c4": [lambda r, s, v, e, c, h: r.update(checkC3_rel=2e-3),
                    lambda r, s, v, e, c, h: r.update(checkC4_gPq_rel=2e-5),
                    lambda r, s, v, e, c, h: r.update(checkC4_lap_rel=-2e-5)],
        "5_sp10": [lambda r, s, v, e, c, h: v.update(value=190.8),
                   lambda r, s, v, e, c, h: v["checks"].update({"7_steps_fall": True}),
                   lambda r, s, v, e, c, h: v["checks"].update({"2_norm": False}),
                   lambda r, s, v, e, c, h: v["checks"].pop("8_sq1"),
                   lambda r, s, v, e, c, h: v.update(reading="basis step"),
                   lambda r, s, v, e, c, h: v.update(s_14=v["s_14"] + 1e-12),
                   lambda r, s, v, e, c, h: v.update(s_12=v["s_12"] + 1e-12),
                   lambda r, s, v, e, c, h: v.update(D14=v["D14"] * 2), lambda r, s, v, e, c, h: v.update(rule="SP8"),
                   lambda r, s, v, e, c, h: e.update(chunk=1000)],
        "6_components": [lambda r, s, v, e, c, h: c["Af"].update(n=910),
                         lambda r, s, v, e, c, h: c["Bf"].update(nonzero=False),
                         lambda r, s, v, e, c, h: c.update(mantissa_bits=[53, 64]),
                         lambda r, s, v, e, c, h: c.update(arithmetic=["double", "longdouble"])],
    }


@pytest.mark.parametrize("check,breaker", [(c, b) for c, bs in _breakers().items() for b in bs],
                         ids=[f"{c}-{i}" for c, bs in _breakers().items() for i in range(len(bs))])
def test_rule_gives_no_reading_when_a_check_fails(check, breaker):
    row, sp10_row, sp10_val, sp8_row, comp, hosts = _made_up()
    breaker(row, sp10_row, sp10_val, sp8_row, comp, hosts)
    res = s11.apply_rule(row, sp10_row, sp10_val, sp8_row, comp, hosts=hosts)
    assert res["reading"] is None and res["checks"][check] is False, res["checks"]
    assert "R" not in res


def test_missing_inputs_give_no_reading(tmp_path):
    res, lines = s11.reading(rows_dir=tmp_path, write=False)
    assert res["reading"] is None and res["checks"] == {"inputs_present": False}
    row, sp10_row, sp10_val, sp8_row, comp, hosts = _made_up()
    assert s11.apply_rule(row, sp10_row, sp10_val, sp8_row, None, hosts)["checks"] == {"inputs_present": False}
    assert s11.apply_rule(row, sp10_row, sp10_val, sp8_row, comp, None)["checks"]["1_parts"] is False


def _committed_parts():
    return sorted(s11.PARTS_DIR.glob("omega14_n8_chunk1000_part*of6.json")) if s11.PARTS_DIR.exists() else []


@pytest.mark.skipif(not _committed_parts(), reason="no part of SP11's row is committed yet")
def test_committed_parts():
    """Each committed part is one of the six parts of (14, 8, 1000): its chunk range, N, SP10's energy, long double
    with a 64-bit mantissa, one thread, and a host record with the commit it ran at."""
    n_points = 2180464
    seen = set()
    for f in _committed_parts():
        p = json.loads(f.read_text())
        k = p["part"]
        assert f.name == s11.part_file(k).name and k not in seen
        seen.add(k)
        assert (p["omega"], p["quadrature_n"], p["chunk"], p["of"]) == (14, 8, 1000, 6)
        assert p["N"] == 1360 and p["n_points"] == n_points and p["n_chunks"] == 2181
        assert tuple(p["chunk_range"]) == s4.chunk_starts(n_points, 1000, k, 6)[1]
        assert p["arithmetic"] == "longdouble" and p["longdouble_mantissa_bits"] == 64 and p["threads"] == "1"
        assert set(p["host"]) == HOST_KEYS
        assert p["host"]["commit"] and len(p["host"]["commit"]) == 40
        assert len(p["vectors"]["b"][0]) == 1360
        assert p["E"] == E14


@pytest.mark.skipif(not HAVE_ROW, reason="SP11's row or reading is not committed yet")
def test_committed_reading_reproduced():
    res, lines = s11.reading(write=False)
    stored = json.loads(s11.READING_FILE.read_text())
    assert json.loads(json.dumps(res, default=str)) == stored
    assert s11.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
    assert stored["reading"] in (None, "A", "B", "C")
