"""Tests of rule SP12 (helium/w5/sp12_cpu_parts14.py, W5 run 60): part 0 of SP11's and of SP10's Omega = 14 rows of
S_HR(2^3P), each run again on another run's CPU and compared component by component with the committed part (a
measurement of the CPU dependence, no value).

The part command is run at Omega = 2 on a truncated order-4 rule (monkeypatched, as tests/test_w5_sp11.py does). The
comparison, the reading and the checks are tested on made-up parts built from the committed parts of SP10 and SP11
(made-up host records and perturbed vectors; the numbers mean nothing, the identities are what is tested). The
committed inputs (both rows' parts and SP11's reading) must pass as they stand. SP12's own parts, once committed,
are checked for their range, arithmetic and host record; the reading, once committed, is reproduced."""

import copy
import json
import sys
import pathlib

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sp12_cpu_parts14 as s12  # noqa: E402
import sp11_shr_p_chunk14 as s11  # noqa: E402
import sp10_shr_p_omega14 as s10  # noqa: E402
import sp6_shr_p_ld as s6  # noqa: E402
import ea_prime as ep  # noqa: E402

AMD = "AMD EPYC 7763 64-Core Processor"
INTEL = "Intel(R) Xeon(R) 6975P-C"
E14 = "-2.133164190778984231028"            # SP10's row's energy (NOTES 67c)
HAVE_PARTS = all(s12.part_file(w).exists() for w in s12.ROWS)
HAVE_READING = HAVE_PARTS and s12.READING_FILE.exists()


def test_rule_constants():
    assert s12.ROWS == {"sp11": (14, 8, 1000), "sp10": (14, 8, 1500)}
    assert s12.ROWS["sp11"] == s11.ROW and s12.ROWS["sp10"] == s10.ROW == s11.SP10_ROW
    assert (s12.PART, s12.OF) == (0, 6) and s12.N_ROW == 1360 and s12.N_BASIS_COMPONENTS == 17680
    assert (s12.M_FRACTION, s12.G_FRACTION) == (0.1, 1e-3)
    assert s12.part_file("sp11").name == "omega14_n8_chunk1000_part0of6.json"
    assert s12.part_file("sp10").name == "omega14_n8_chunk1500_part0of6.json"
    assert s12.PARTS_DIR.parent.name == "sp12_rows"
    assert s12.committed_part_file("sp11").parent == s11.PARTS_DIR
    assert s12.committed_part_file("sp10").parent == s10.PARTS_DIR
    assert s12.SP11_CHECKS == tuple(json.loads(s11.READING_FILE.read_text())["checks"])


def test_part_command_refuses_to_run_a_part_twice(tmp_path, monkeypatch):
    f = s12.part_file("sp11", tmp_path)
    f.write_text("{}\n")
    monkeypatch.setattr(s6, "run_part", lambda *a, **k: pytest.fail("run_part must not be called"))
    monkeypatch.setattr(sys, "argv", ["sp12", "part", "--which", "sp11", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="never run twice"):
        s12.main()
    assert f.read_text() == "{}\n"


def test_part_command_needs_which(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, "argv", ["sp12", "part", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit):
        s12.main()


def test_part_command_at_omega_2(tmp_path, monkeypatch):
    """Both part commands at Omega = 2 on a truncated order-4 rule: part 0 of 6, long double, the host record of
    SP11 (with the kernels), the row and chunk the command names."""
    r1, r2, r12, w = ep.log_rule(4)
    rule = (r1[:9000], r2[:9000], r12[:9000], w[:9000])
    monkeypatch.setattr(ep, "log_rule", lambda n: rule)
    monkeypatch.setattr(s12, "ROWS", {"sp11": (2, 4, 1000), "sp10": (2, 4, 1500)})
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    for which, chunk in (("sp11", 1000), ("sp10", 1500)):
        monkeypatch.setattr(sys, "argv", ["sp12", "part", "--which", which, "--outdir", str(tmp_path)])
        s12.main()
        p = json.loads(s12.part_file(which, tmp_path).read_text())
        assert (p["omega"], p["quadrature_n"], p["chunk"], p["part"], p["of"]) == (2, 4, chunk, 0, 6)
        assert p["arithmetic"] == "longdouble" and p["longdouble_mantissa_bits"] == 64 and p["threads"] == "1"
        assert set(p["host"]) == set(s11.host_info()) and p["host"]["cpu"]
        assert "SP12" in p["label"]


@pytest.fixture(scope="module")
def committed():
    old = {w: s12.load_committed_parts(w) for w in s12.ROWS}
    rd = json.loads(s11.READING_FILE.read_text())
    return old, rd


def test_committed_inputs_are_as_stated(committed):
    old, rd = committed
    for w, chunk in (("sp11", 1000), ("sp10", 1500)):
        assert len(old[w]) == 6 and [p["part"] for p in old[w]] == list(range(6))
        assert all(p["N"] == 1360 and p["E"] == E14 and p["chunk"] == chunk for p in old[w])
    assert old["sp11"][0]["host"]["cpu"] == INTEL and old["sp10"][0]["host"]["cpu"] == AMD
    assert rd["rule"] == "SP11" and rd["reading"] == "A" and all(rd["checks"].values())
    assert s12.rho_of(rd["components"]) == pytest.approx(5.898e-8, rel=1e-3)


def _perturb(part, eps, key="vectors", k="b"):
    """Multiply one stored long-double vector of a part by 1 + eps x (alternating signs)."""
    v = s6.join_ld(*part[key][k])
    sign = np.where(np.arange(v.size) % 2 == 0, 1, -1).astype(np.longdouble)
    part[key][k] = list(s6.split_ld(v * (1 + np.longdouble(eps) * sign)))
    return part


def _made_up(committed, eps_m=0.0, eps_c=0.0):
    """The committed parts 0 as 'parts run here': SP11's with an AMD host record (so the machine differs), SP10's as
    it is (the same CPU model); each optionally perturbed."""
    old, rd = committed
    new = {w: copy.deepcopy(old[w][0]) for w in s12.ROWS}
    new["sp11"]["host"] = dict(new["sp11"]["host"], cpu=AMD)
    new["sp11"]["threads"] = new["sp10"]["threads"] = "1"
    if eps_m:
        _perturb(new["sp11"], eps_m)
    if eps_c:
        _perturb(new["sp10"], eps_c)
    return new, old, rd


def test_reading_on_identical_parts_is_g(committed):
    new, old, rd = _made_up(committed)
    res = s12.apply_rule(new, old, rd)
    assert all(res["checks"].values()) and len(res["checks"]) == 4, res["checks"]
    assert res["rho_c"] == 0 and res["rho_m"] == 0 and res["control_identical"] is True
    assert res["reading"] == "G"
    c = res["comparisons"]["sp11"]
    assert c["part"]["basis_vectors"] == {"n_differ": 0, "n": 17680} and c["sums"]["n_differ"] == 0


@pytest.mark.parametrize("eps_m,eps_c,want", [(1e-3, 0.0, "M"), (0.0, 1e-3, "N"), (1e-3, 1e-3, "N")])
def test_reading_on_perturbed_parts(committed, eps_m, eps_c, want):
    new, old, rd = _made_up(committed, eps_m=eps_m, eps_c=eps_c)
    res = s12.apply_rule(new, old, rd)
    assert all(res["checks"].values()), res["checks"]
    assert res["reading"] == want == s12.classify(res["rho_c"], res["rho_m"], res["rho_11"])
    if eps_m:
        assert res["rho_m"] > 0 and res["comparisons"]["sp11"]["part"]["basis_vectors"]["n_differ"] > 0
        assert res["comparisons"]["sp11"]["vector_norm_max_of"] == "vectors.b"
        assert res["comparisons"]["sp11"]["vector_norm_max"] == pytest.approx(1e-3, rel=1e-6)
    if eps_c:
        assert res["control_identical"] is False


def test_the_row_comparison_is_the_part_comparison_on_the_rows_scale(committed):
    """(b): only part 0 changes, so the row's components change by the same amount as the part's, divided by the
    row's components instead of the part's."""
    new, old, rd = _made_up(committed, eps_m=1e-6)
    c = s12.compare_pair(new["sp11"], old["sp11"])
    va = s6.add_parts([new["sp11"]] + old["sp11"][1:])
    vb = s6.add_parts(old["sp11"])
    pa, pb = s6.add_parts([new["sp11"]]), s6.add_parts([old["sp11"][0]])
    import sp9_shr_p_chunk as s9
    for name, x, y, px, py in zip(("Af", "Bf"), s9.rhs(va), s9.rhs(vb), s9.rhs(pa), s9.rhs(pb)):
        d_row, d_part = np.array(x - y, dtype=float), np.array(px - py, dtype=float)
        assert np.allclose(d_row, d_part, rtol=1e-6, atol=1e-30)
        rel = np.abs(d_row / np.array(y, dtype=float))
        assert c["row"][name]["rms_rel"] == pytest.approx(float(np.sqrt(np.mean(rel * rel))), rel=1e-6)


def test_classify_lines():
    r = 5.898e-8
    assert s12.classify(0.0, 0.1 * r, r) == "M"
    assert s12.classify(0.0, 1e-3 * r, r) == "G"
    assert s12.classify(0.0, 1e-2 * r, r) == "P"
    assert s12.classify(1.01e-3 * r, 0.0, r) == "N"
    assert s12.classify(1e-3 * r, 0.5 * r, r) == "M"
    assert set(s12.READINGS) == {"N", "M", "G", "P"}


def _breakers():
    def setp(w, **kw):
        return lambda new, old, rd: new[w].update(**kw)

    def seth(w, **kw):
        return lambda new, old, rd: new[w].update(host=dict(new[w]["host"], **kw))

    return {
        "1_parts": [setp("sp11", N=1359), setp("sp10", E="-2.133164190777730619000"), setp("sp11", part=1),
                    setp("sp10", of=4), setp("sp11", chunk=1500), setp("sp10", omega=12),
                    setp("sp11", arithmetic="double"), setp("sp10", longdouble_mantissa_bits=53),
                    setp("sp11", threads="4"), setp("sp10", threads=None), setp("sp11", chunk_range=[0, 364]),
                    setp("sp10", n_chunks=1453), setp("sp11", n_points=2180000), setp("sp10", host={}),
                    lambda new, old, rd: old["sp11"].__setitem__(0, dict(old["sp11"][0], part=1))],
        "2_cpus": [seth("sp10", cpu=INTEL), seth("sp11", cpu=INTEL), seth("sp11", cpu=None),
                   lambda new, old, rd: old["sp10"].__setitem__(0, dict(old["sp10"][0], host={"cpu": INTEL}))],
        "3_sp11": [lambda new, old, rd: rd.update(rule="SP10"), lambda new, old, rd: rd.update(reading="B"),
                   lambda new, old, rd: rd["checks"].update({"2_norm": False}),
                   lambda new, old, rd: rd["checks"].pop("5_sp10")],
        "4_coverage": [lambda new, old, rd: new["sp11"]["vectors"].update(
                           b=[x[:1359] for x in new["sp11"]["vectors"]["b"]]),
                       lambda new, old, rd: new["sp10"]["weak"].pop("gy")],
    }


@pytest.mark.parametrize("check,i", [(c, i) for c, fs in _breakers().items() for i in range(len(fs))])
def test_each_check_can_fail(committed, check, i):
    new, old, rd = _made_up(committed)
    old = {w: list(old[w]) for w in old}
    rd = copy.deepcopy(rd)
    _breakers()[check][i](new, old, rd)
    try:
        res = s12.apply_rule(new, old, rd)
    except (KeyError, ValueError):
        assert check == "4_coverage"          # a vector of the wrong size or a missing one cannot be compared
        return
    assert res["reading"] is None
    assert res["checks"].get(check) is False, res["checks"]


def test_missing_inputs_give_no_reading(committed):
    new, old, rd = _made_up(committed)
    for case in ({"sp11": None, "sp10": new["sp10"]}, {"sp11": new["sp11"]}):
        res = s12.apply_rule(case, old, rd)
        assert res["reading"] is None and res["checks"] == {"inputs_present": False}
    assert s12.apply_rule(new, {"sp11": old["sp11"], "sp10": old["sp10"][:5]}, rd)["reading"] is None
    assert s12.apply_rule(new, old, None)["reading"] is None


def test_reading_command_without_parts(tmp_path):
    res, lines = s12.reading(parts_dir=tmp_path / "parts", write=False)
    assert res["reading"] is None and res["checks"] == {"inputs_present": False}
    assert any("missing" in x for x in lines)


@pytest.mark.skipif(not HAVE_PARTS, reason="SP12's parts are not committed yet")
def test_committed_parts():
    old = {w: json.loads(s12.committed_part_file(w).read_text()) for w in s12.ROWS}
    for w, chunk in (("sp11", 1000), ("sp10", 1500)):
        p = json.loads(s12.part_file(w).read_text())
        assert (p["omega"], p["quadrature_n"], p["chunk"], p["part"], p["of"]) == (14, 8, chunk, 0, 6)
        assert p["N"] == 1360 and p["E"] == E14 and p["chunk_range"] == old[w]["chunk_range"]
        assert p["arithmetic"] == "longdouble" and p["longdouble_mantissa_bits"] == 64 and p["threads"] == "1"
        assert p["host"]["cpu"] == AMD and p["host"]["commit"] and "SP12" in p["label"]


@pytest.mark.skipif(not HAVE_READING, reason="SP12's reading is not committed yet")
def test_committed_reading_is_reproduced(tmp_path):
    res, lines = s12.reading(reading_file=tmp_path / "r.json", output_file=tmp_path / "o.txt")
    stored = json.loads(s12.READING_FILE.read_text())
    assert (tmp_path / "o.txt").read_text() == s12.OUTPUT_FILE.read_text()
    assert stored["reading"] == res["reading"] and stored["checks"] == res["checks"]
    assert stored["rho_m"] == res["rho_m"] and stored["rho_c"] == res["rho_c"]


@pytest.mark.skipif(not (HAVE_PARTS and (W5 / "sp12_breakdown.json").exists()),
                    reason="SP12's parts or the breakdown are not committed yet")
def test_committed_breakdown_is_reproduced():
    """The exploratory breakdown (sp12_breakdown.py, after SP12's reading) from the committed parts: part 0 of both
    rows covers the same points, and the stored norm-wise changes are reproduced."""
    import sp12_breakdown as bd
    stored = json.loads(bd.OUT_JSON.read_text())
    new = json.loads(s12.part_file("sp11").read_text())
    p11, p10 = s12.load_committed_parts("sp11"), s12.load_committed_parts("sp10")
    assert new["chunk_range"] == [0, 363] and p10[0]["chunk_range"] == [0, 242] and 363 * 1000 == 242 * 1500
    for key, (a, b) in {"machine_alone_part0": ([new], [p11[0]]), "chunk_alone_part0": ([new], [p10[0]])}.items():
        got = bd.breakdown(a, b)
        for k in ("Af", "Bf", "vectors.b", "weak.qr"):
            assert got["vectors"][k]["rel_change"] == pytest.approx(stored[key]["vectors"][k]["rel_change"],
                                                                    rel=1e-9, abs=1e-30)
    assert stored["chunk_alone_part0"]["vectors"]["Af"]["rel_change"] < 1e-17
    assert stored["machine_alone_part0"]["vectors"]["Af"]["rel_change"] < 1e-10
    assert stored["chunk_and_machine_rows"]["vectors"]["Af"]["rel_change"] > 1e-7
