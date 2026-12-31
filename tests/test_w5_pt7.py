"""Tests of helium/w5/pt7_spin_rows_chunk1000_p.py (W5 run 71): rule PT7, PT1's rows at (12, 10) with chunks of
1000 points and check D' (the cross form). The fast tests use a tiny basis (Omega = 2, order 3) for the assembly's
copy and the cross form's algebra; one slow test splits and merges a tiny row; the rest read the committed files."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt7_spin_rows_chunk1000_p as R  # noqa: E402

pt = R.pt


@pytest.fixture(scope="module")
def tiny():
    """The state at Omega = 2, its exact matrices and PT1's quadrature sums at order 3 with chunks of 1000."""
    st, S, H = pt.sp1.solve_p(2, prec=512)
    acc = pt.quadrature_sums(st, n=3, chunk=R.CHUNK, check_b=True, log=lambda *a: None)
    return st, S, H, acc


def test_constants():
    assert R.CHUNK == 1000 and R.K_PARTS == 4 and R.VALUE_ROW == (12, 10)
    assert R.N_POINTS == 4259960 and R.N_CHUNKS == 4260
    assert R.LIMIT_SG == 1e-4 and R.LIMIT_X == 1e-3
    assert R.pt1.CHUNK == 1500 and R.pt1.NOISE_EPS == 1e-13


@pytest.mark.parametrize("parts", [2, 4])
def test_parts_cover_the_rule_in_chunks_of_1000(parts):
    full = pt.ep.log_rule(3)
    size = full[0].size
    seen, points = [], 0
    for k in range(parts):
        pts, mine = R.split.part_points(3, parts, k, chunk=R.CHUNK)
        assert mine == [c for c in range(-(-size // R.CHUNK)) if c % parts == k]
        seen += mine
        points += pts[0].size
    assert sorted(seen) == list(range(-(-size // R.CHUNK))) and points == size


def test_extended_assembly_is_the_original_bit_for_bit(tiny):
    st, S, H, acc = tiny
    for units in pt.VARIANTS.values():
        a, ra = pt.assemble_variant(st, S, H, acc, units)
        b, rb = R.assemble_variant_x(st, S, H, acc, units)
        assert ra == rb
        for lab in a:
            assert set(b[lab]) == set(a[lab]) | set(R.ADDED_KEYS)
            for k in a[lab]:
                assert a[lab][k] == b[lab][k], (lab, k)
    assert pt.assemble_variant is not R.assemble_variant_x
    with R.extended_assembly():
        assert pt.assemble_variant is R.assemble_variant_x
    assert pt.assemble_variant is not R.assemble_variant_x


def exact_inputs(st, S, H, acc):
    """check D's quadrature inputs replaced by their counterparts from the exact matrices (rounded to double)."""
    acc = dict(acc)
    y = acc["y"]
    x = np.array([float(v.mid()) for v in st.x])
    Ss, Ts, Vs, Ws = pt.singlet_p.build_components_p_sigma(st.basis, 1)
    mats = {"B": (S, H), "C": (Ss, Ts - 2 * Vs + Ws)}
    E = float(st.energy.mid())
    for fam, (Sm, Hm) in mats.items():
        sy = 3 * (pt.to_float(Hm) @ y - E * (pt.to_float(Sm) @ y))
        acc[(fam, "s_gy")] = sy
        acc[(fam, "gyy")] = float(y @ sy)
        acc[(fam, "psi_y")] = float(3 * x @ (pt.to_float(Sm) @ y))
        for c in pt.UNITS:
            acc[(fam, "ay", c)] = float(y @ acc[(fam, "s_a", c)])
    return acc


def test_exact_inputs_close_both_forms_of_check_d(tiny):
    st, S, H, acc = tiny
    ex = exact_inputs(st, S, H, acc)
    for units in pt.VARIANTS.values():
        out, _ = R.assemble_variant_x(st, S, H, ex, units)
        for lab in out:
            assert out[lab]["checkD_T_rel"] < 1e-10, lab
            assert out[lab]["checkDx_T_rel"] < 1e-10, lab
    # with the quadrature's inputs, at this coarse order, both gaps are visible
    out, _ = R.assemble_variant_x(st, S, H, acc, ("N", "E"))
    assert all(out[lab]["checkDx_T_rel"] > 1e-6 for lab in out)


@pytest.mark.parametrize("what", ["ay", "psi_y", "s_gy"])
def test_cross_form_sees_a_planted_error(tiny, what):
    """A wrong input of the cross form (a factor 1.05 on one of them) shows above the limit (a factor 1.01 on
    ay_N gives 9.9e-4 for 3P^o at this basis, just below it; the exact inputs give about 1e-13)."""
    st, S, H, acc = tiny
    ex = exact_inputs(st, S, H, acc)
    for fam in pt.FAMILIES:
        if what == "ay":
            ex[(fam, "ay", "N")] *= 1.05
        elif what == "psi_y":
            ex[(fam, "psi_y")] = ex[(fam, "psi_y")] * 1.01 + 1e-3
        else:
            ex[(fam, "s_gy")] = ex[(fam, "s_gy")] * 1.05
    out, _ = R.assemble_variant_x(st, S, H, ex, ("N", "E"))
    if what == "psi_y":  # the state's projector enters 3P^o (Q_B) only
        assert out["3Po"]["checkDx_T_rel"] > 1e-6 and out["1Po"]["checkDx_T_rel"] < 1e-10
    else:
        assert all(out[lab]["checkDx_T_rel"] > R.LIMIT_X for lab in out)


def test_check_d_prime_and_reading_rq_on_made_up_rows():
    def made(g, sg, gx):
        forms = {v: {lab: {"checkD_T_rel": g, "checkD_sg_dev": sg, "checkDx_T_rel": gx} for lab in R.LABELS}
                 for v in R.VARIANTS}
        return {"forms": forms, "N": 910, "E": "-2.13", "rule": "PT4", "chunk": 1500, "omega": 12,
                "quadrature_n": 10}
    c = R.check_d_prime(made(3e-3, 5e-8, 2e-6))
    assert c["(5'a) check D, s_g"][0] and c["(5'b) check D, cross form"][0]
    c = R.check_d_prime(made(3e-3, 5e-8, 2e-3))
    assert not c["(5'b) check D, cross form"][0]
    c = R.check_d_prime(made(3e-3, 2e-4, 2e-6))
    assert not c["(5'a) check D, s_g"][0]
    four = made(1e-3, 5e-8, 0)
    assert R.reading_rq(made(1.5e-3, 5e-8, 0), four)["3Po"]["reading"] == "summation order"
    assert R.reading_rq(made(1.005e-3, 5e-8, 0), four)["3Po"]["reading"] == "fixed by the points"
    assert R.reading_rq(made(1.05e-3, 5e-8, 0), four)["3Po"]["reading"] == "not decided"
    other = dict(four, chunk=1000)
    assert R.reading_rq(made(1.5e-3, 5e-8, 0), other) is None


def test_part_and_merge_refuse(tmp_path, monkeypatch):
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    with pytest.raises(SystemExit):
        R.run_part(0, directory=tmp_path)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    with pytest.raises(SystemExit):
        R.run_part(4, directory=tmp_path)
    R.part_file(0, tmp_path).write_text("{}")
    with pytest.raises(SystemExit):
        R.run_part(0, directory=tmp_path)
    with pytest.raises(SystemExit):
        R.run_merge(rows_dir=tmp_path, parts_dir=tmp_path)
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    with pytest.raises(SystemExit):
        R.load_parts(tmp_path)


@pytest.mark.slow
def test_split_and_merge_with_chunks_of_1000_at_a_tiny_basis():
    """form_part and form_merged_row at (2, 3) in two parts against the unsplit row with the extended assembly."""
    with R.extended_assembly():
        one = pt.row(2, n=3, chunk=R.CHUNK, noise_eps=R.pt1.NOISE_EPS, check_b=True, log=lambda *a: None)
    parts = [R.form_part(2, 3, 2, k, R.CHUNK, log=lambda *a: None) for k in range(2)]
    two = R.form_merged_row(parts, log=lambda *a: None)
    assert two["chunk"] == R.CHUNK and two["split"]["parts"] == 2
    for v in one["rows"]:
        for lab in one["rows"][v]:
            for k, a in one["rows"][v][lab].items():
                assert abs(two["rows"][v][lab][k] - a) <= 1e-12 * max(1.0, abs(a)), (v, lab, k)
            f1, f2 = one["forms"][v][lab], two["forms"][v][lab]
            for k in ("checkDx_T_rel", "checkD_T_rel", "checkD_sg_dev"):
                assert abs(f2[k] - f1[k]) <= 1e-6 * f1[k], (v, lab, k)
    assert pt.assemble_variant is not R.assemble_variant_x


def stand_in(gx=2e-6, chunk=None):
    """A stand-in for PT7's row and parts, made from PT4's committed row (its rows and checks) with made-up
    cross-form numbers and parts; for testing apply_rule's code only (no new number)."""
    four = json.loads(R.pt4.row_file().read_text())
    new = json.loads(json.dumps(four))
    new["chunk"] = R.CHUNK if chunk is None else chunk
    new["rule"] = "PT7"
    for v in new["forms"]:
        for lab in new["forms"][v]:
            new["forms"][v][lab].update({"checkDx_T_rel": gx, "checkDx_dev": gx, "checkDx_scale": 1.0,
                                         "checkD_T_dev": 0.0, "checkD_T_scale": 1.0})
    parts = []
    for k in range(R.K_PARTS):
        mine = [c for c in range(R.N_CHUNKS) if c % R.K_PARTS == k]
        pts = sum(min(R.CHUNK, R.N_POINTS - c * R.CHUNK) for c in mine)
        parts.append({"rule": "PT7", "tool": "pt_split_p", "parts": R.K_PARTS, "index": k, "threads": "1",
                      "omega": 12, "quadrature_n": 10, "chunk": R.CHUNK, "N": new["N"], "E": new["E"],
                      "chunks": mine, "points": pts, "seconds": 100 + k, "host": {"cpu": "x"}, "peak_rss_kB": 1})
    new["split"] = {"parts": R.K_PARTS, "part_seconds": [p["seconds"] for p in parts],
                    "part_hosts": [p["host"] for p in parts], "part_threads": ["1"] * R.K_PARTS,
                    "part_peak_rss_kB": [1] * R.K_PARTS}
    return {R.VALUE_ROW: new}, parts, four


@pytest.mark.skipif(not R.pt4.row_file().exists(), reason="PT4's committed row is not here")
def test_apply_rule_runs_on_a_stand_in():
    rows, parts, four = stand_in()
    pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows, pt4_row = R.load_inputs()
    res, text = R.apply_rule(rows, parts, pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows, pt4_row)
    assert all(v[0] for v in res["checks"].values()), res["checks"]
    assert list(res["checks"]) == ["(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5'a) check D, s_g",
                                   "(5'b) check D, cross form", "(6a) PT1's file", "(6b) PT1's committed rows",
                                   "(6c) PT3's file and row", "(6d') settings and parts",
                                   "(6e) the plain sum continues"]
    # the stand-in's rows are PT4's, so the values are PT4's candidates and the rows' changes are zero
    p4 = json.loads(R.pt4.VALUE_FILE.read_text())
    for lab in R.LABELS:
        assert res["rows"][lab]["value"] == p4["rows"][lab]["variants"][res["rows"][lab]["variant"]]["candidate_value"]
    assert all(v == 0 for d in res["row_changes_from_pt4"].values() for v in d.values())
    assert {lab: d["reading"] for lab, d in res["reading_RQ"].items()} == {"3Po": "fixed by the points",
                                                                          "1Po": "fixed by the points"}
    assert "Rule PT7" in text and "Reading RQ" in text
    # a failed cross form, or another chunk, gives no value for either row
    for bad in (stand_in(gx=2e-3), stand_in(chunk=1500)):
        res, _ = R.apply_rule(bad[0], bad[1], pt1_value, pt1_rows, pt3_reading, pt3_rows, pt2_rows, pt4_row)
        assert all(res["rows"][lab]["value"] is None for lab in R.LABELS)


PARTS_EXIST = all(R.part_file(k).exists() for k in range(R.K_PARTS))
ROW_EXISTS = R.row_file().exists()
VALUE_EXISTS = R.VALUE_FILE.exists()


@pytest.mark.skipif(not PARTS_EXIST, reason="PT7's parts are not committed yet")
def test_committed_parts_are_rule_pt7s_and_merge():
    parts = R.load_parts()
    assert [p["index"] for p in parts] == list(range(R.K_PARTS))
    for p in parts:
        assert (p["rule"], p["tool"], p["threads"], p["chunk"], p["omega"], p["quadrature_n"], p["parts"]) == \
            ("PT7", "pt_split_p", "1", R.CHUNK, 12, 10, R.K_PARTS)
        assert p["chunks"] == [c for c in range(R.N_CHUNKS) if c % R.K_PARTS == p["index"]]
    assert sum(p["points"] for p in parts) == R.N_POINTS
    assert len({(p["N"], p["E"]) for p in parts}) == 1
    acc = R.split.merge_sums(parts)
    assert np.array_equal(acc["y"], np.random.default_rng(pt.Y_SEED).standard_normal(parts[0]["N"]))
    four = json.loads(R.pt4.row_file().read_text())
    assert (parts[0]["N"], parts[0]["E"]) == (four["N"], four["E"])  # PT4's state


@pytest.mark.skipif(not (PARTS_EXIST and ROW_EXISTS), reason="PT7's row is not committed yet")
def test_committed_row_is_the_rules_merge():
    row = R.load_rows()[R.VALUE_ROW]
    parts = R.load_parts()
    assert row["rule"] == "PT7" and row["threads"] == "2" and row["chunk"] == R.CHUNK
    assert R.split_check(row, parts)[0]
    for v in row["forms"]:
        for lab in row["forms"][v]:
            assert set(R.ADDED_KEYS) <= set(row["forms"][v][lab])


@pytest.mark.skipif(not (PARTS_EXIST and ROW_EXISTS and VALUE_EXISTS), reason="PT7 is not applied yet")
def test_committed_value_is_the_rule_applied_once(monkeypatch):
    res, text = R.apply_rule(R.load_rows(), R.load_parts(), *R.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads(R.VALUE_FILE.read_text())
    assert text == R.OUTPUT_FILE.read_text()
    with pytest.raises(SystemExit):
        R.main(["value"])
