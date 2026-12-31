"""Tests of rule PT10 (helium/w5/pt10_spin_rows_y1_p.py, W5 run 76): PT1's two P^o rows of 2^3P at (12, 10) in four
parts with check D's y = PT9's Y1 per family, and of the optional y input it needs in pt_transformed_p.quadrature_sums
and pt_split_p. The fast tests use no state; the slow one runs the whole chain at a tiny basis (Omega = 2, order 3)."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt10_spin_rows_y1_p as R  # noqa: E402

S = R.split
PT = R.pt
_RULES = {}
_LOG_RULE = PT.ep.log_rule


@pytest.fixture(autouse=True)
def cached_rule(monkeypatch):
    """ea_prime.log_rule, built once per order for the whole module (the arrays are only read)."""
    def cached(n=8, *args, **kwargs):
        if args or kwargs:
            return _LOG_RULE(n, *args, **kwargs)
        if n not in _RULES:
            _RULES[n] = _LOG_RULE(n)
        return _RULES[n]

    monkeypatch.setattr(PT.ep, "log_rule", cached)


def test_constants_are_pt4s_and_pt1s():
    assert R.VALUE_ROW == (12, 10) and R.K_PARTS == 4 and R.N_CHUNKS == 2840 and R.N_POINTS == 4259960
    assert R.LABELS == ("3Po", "1Po") and R.FAM_OF == {"3Po": "B", "1Po": "C"} and R.PREC == 512
    assert PT.Y_SEED == 20261230 and R.pt1.CHUNK == 1500 and R.pt1.NOISE_EPS == 1e-13


def test_pt1_y_is_quadrature_sums_default_y():
    assert np.array_equal(R.pt1_y(17), np.random.default_rng(20261230).standard_normal(17))


def test_pt9_lams_and_candidate():
    lams, ok = R.pt9_lams()
    d = json.loads(R.PT9_JSON.read_text())
    assert ok is True
    for lab in R.LABELS:
        assert lams[lab] == d["families"][lab]["vectors"]["Y1"]["lam"] > 0
        assert d["readings"]["families"][lab]["RF"]["Y1"] == "marginal"
    bad = json.loads(json.dumps(d))
    bad["readings"]["families"]["1Po"]["RF"]["Y1"] = "does not fit"
    assert R.pt9_lams(bad)[1] is False
    bad = json.loads(json.dumps(d))
    bad["all_checks_pass"] = False
    assert R.pt9_lams(bad)[1] is False


def test_pt9_forecast_repeats_notes_84d():
    f = R.pt9_forecast()
    assert math.isclose(f["3Po"]["median_gap"], 2.0e-5, rel_tol=0.01)
    assert math.isclose(f["1Po"]["median_gap"], 9.24e-5, rel_tol=0.01)
    assert f["3Po"]["eps_star"] == pytest.approx(1.78e-15, rel=1e-2)
    assert f["1Po"]["eps_star"] == pytest.approx(4.99e-15, rel=1e-3)


def made_up_acc(seed, n=4, ys=None):
    rng = np.random.default_rng(seed)
    acc = {"norm": float(rng.random()), "checkA": float(rng.random()), "checkA_scale": float(rng.random()),
           ("B", "s_a", "N"): rng.standard_normal(n), ("C", "au", "N", "E"): float(rng.standard_normal()),
           "seconds": 3.0}
    ys = ys or {"B": np.arange(1.0, n + 1), "C": -np.arange(1.0, n + 1) / 3}
    for fam, v in ys.items():
        acc[(fam, "y")] = np.array(v, dtype=float)
    return acc


def made_up_parts(K=2, accs=None):
    recs = []
    for k in range(K):
        pts, mine = S.part_points(3, K, k)
        acc = made_up_acc(10 + k) if accs is None else accs[k]
        recs.append({"tool": "pt_split_p", "omega": 2, "quadrature_n": 3, "chunk": S.pt1.CHUNK, "parts": K,
                     "index": k, "chunks": mine, "points": int(pts[0].size), "N": 4, "E": "-2.1",
                     "sums": S.encode(acc), "seconds": 1, "host": {}, "threads": "1", "peak_rss_kB": 1,
                     "rule": "PT10"})
    return recs


def test_per_family_y_round_trips_and_is_kept_not_added():
    recs = made_up_parts(3)
    back = S.decode(json.loads(json.dumps(recs[0]["sums"])))
    assert ("B", "y") in back and ("C", "y") in back and "y" not in back
    m = S.merge_sums(recs)
    assert np.array_equal(m[("B", "y")], np.arange(1.0, 5.0))
    assert np.array_equal(m[("C", "y")], -np.arange(1.0, 5.0) / 3)
    accs = [made_up_acc(10 + k) for k in range(3)]
    assert m["norm"] == (accs[0]["norm"] + accs[1]["norm"]) + accs[2]["norm"]


def test_merge_refuses_a_per_family_y_that_differs():
    accs = [made_up_acc(10), made_up_acc(11)]
    accs[1][("C", "y")] = accs[1][("C", "y")] * (1 + 2e-16)
    with pytest.raises(ValueError):
        S.merge_sums(made_up_parts(2, accs))


def vec_record(ys, lams=None):
    lams = lams or R.pt9_lams()[0]
    return {"rule": "PT10", "omega": 12, "N": 4, "E": "-2.1", "lam": {R.FAM_OF[lab]: lams[lab] for lab in R.LABELS},
            "y": {f: [float(x) for x in v] for f, v in ys.items()}, "sha256": {f: R.digest(v) for f, v in ys.items()}}


def test_vectors_check_passes_and_fails():
    ys = {"B": np.arange(1.0, 5.0), "C": -np.arange(1.0, 5.0) / 3}
    parts = made_up_parts(2)
    assert R.vectors_check(vec_record(ys), parts)[0] is True
    # a component changed
    ys2 = {"B": ys["B"].copy(), "C": ys["C"].copy()}
    ys2["C"][2] = np.nextafter(ys2["C"][2], 0)
    assert R.vectors_check(vec_record(ys2), parts)[0] is False
    # PT1's single y in a part
    acc = made_up_acc(11)
    acc["y"] = np.ones(4)
    parts2 = made_up_parts(2, [made_up_acc(10), acc])
    assert R.vectors_check(vec_record(ys), parts2)[0] is False
    # lam not PT9's
    lams = dict(R.pt9_lams()[0])
    lams["3Po"] *= 1 + 1e-15
    assert R.vectors_check(vec_record(ys, lams), parts)[0] is False
    # another state
    v = vec_record(ys)
    v["E"] = "-2.2"
    assert R.vectors_check(v, parts)[0] is False


def test_split_check_wants_pt10s_parts():
    parts = made_up_parts(2)
    new = {"N": 4, "E": "-2.1", "split": {"parts": 2}}
    assert R.split_check(new, parts)[0] is False          # 2 parts, not 4
    renamed = [dict(p, rule="PT4") for p in parts]
    assert R.split_check(new, renamed)[0] is False         # PT4's parts are not PT10's


def test_refusals(tmp_path, monkeypatch):
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    with pytest.raises(SystemExit):
        R.run_part(4, directory=tmp_path)
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    with pytest.raises(SystemExit):
        R.run_part(0, directory=tmp_path)                  # parts run with one thread
    with pytest.raises(SystemExit):
        R.load_parts(tmp_path)
    with pytest.raises(SystemExit):
        R.load_rows(tmp_path)
    with pytest.raises(SystemExit):
        R.load_vectors(tmp_path / "none.json")
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    with pytest.raises(SystemExit):
        R.run_merge(tmp_path, tmp_path)                    # the merge runs with two threads
    f = tmp_path / "v.json"
    f.write_text("{}")
    with pytest.raises(SystemExit):
        R.run_vectors(f)                                   # formed once


@pytest.mark.skipif(not R.VECTORS_FILE.exists(), reason="the vectors file is not formed yet")
def test_committed_vectors():
    vec = R.load_vectors()
    pt4_row = json.loads(R.pt4.row_file().read_text())
    lams = R.pt9_lams()[0]
    assert vec["N"] == pt4_row["N"] == 910 and vec["E"] == pt4_row["E"] and vec["prec"] == 512
    assert vec["lam"] == {"B": lams["3Po"], "C": lams["1Po"]} and vec["y_seed"] == 20261230
    y0 = R.pt1_y(910)
    for fam in ("B", "C"):
        y = np.array(vec["y"][fam])
        assert y.shape == (910,) and np.all(np.isfinite(y)) and R.digest(y) == vec["sha256"][fam]
        w = y / (y0 * vec["lam"][fam])                    # 1/sqrt(S_mm): positive, the same sign as y0
        assert np.all(w > 0)
    # PT9's max |Y1| (unscaled), both families
    d = json.loads(R.PT9_JSON.read_text())
    for lab, fam in R.FAM_OF.items():
        m = float(np.max(np.abs(np.array(vec["y"][fam])))) / vec["lam"][fam]
        assert math.isclose(m, d["families"][lab]["vectors"]["Y1"]["max_abs_y"], rel_tol=1e-12)


@pytest.mark.slow
def test_tiny_basis_chain():
    """At (Omega, order) = (2, 3): the y input gives PT1's sums bit for bit when y is PT1's; the vectors follow their
    definition; two parts with Y1-type vectors merge into a row whose rows equal PT1's and whose check D holds."""
    st, Sm, Hm = PT.sp1.solve_p(2, prec=R.PREC)
    N = len(st.basis)
    y0 = R.pt1_y(N)
    a = PT.quadrature_sums(st, n=3, chunk=R.pt1.CHUNK, check_b=True)
    b = PT.quadrature_sums(st, n=3, chunk=R.pt1.CHUNK, check_b=True, ys={"B": y0, "C": y0})
    assert "y" in a and "y" not in b
    for k, v in a.items():
        if k in ("seconds",):
            continue
        if k == "y":
            assert np.array_equal(b[("B", "y")], v) and np.array_equal(b[("C", "y")], v)
            continue
        assert np.array_equal(np.asarray(b[k]), np.asarray(v)), k
    for bad in ({"B": y0}, {"B": y0, "C": y0[:-1]}, {"B": y0, "C": y0 * np.nan}):
        with pytest.raises(ValueError):
            PT.quadrature_sums(st, n=3, ys=bad)
    # the vectors' definition, against a float computation
    lams = R.pt9_lams()[0]
    vec = R.form_vectors(omega=2, lams=lams, log=lambda *x: None)
    Ss = PT.singlet_p.build_components_p_sigma(st.basis, 1)[0]
    for lab, Mx in (("3Po", Sm), ("1Po", Ss)):
        diag = np.array([float(PT.flint.arb_mat(Mx)[m, m].mid()) for m in range(N)])
        want = lams[lab] * y0 / np.sqrt(diag)
        got = np.array(vec["y"][R.FAM_OF[lab]])
        assert np.max(np.abs(got - want) / np.abs(want)) < 1e-14
    # two parts with these vectors, merged; against PT1's unsplit row
    ys = {f: np.array(v) for f, v in vec["y"].items()}
    one = PT.row(2, n=3, chunk=R.pt1.CHUNK, noise_eps=R.pt1.NOISE_EPS, check_b=True)
    parts = [json.loads(json.dumps(S.run_part(2, 3, 2, k, ys=ys, state=st), default=float)) for k in range(2)]
    for p in parts:
        p["rule"] = "PT10"
        p["threads"] = "1"
    assert R.vectors_check(dict(vec, omega=12), parts)[0] is True
    two = S.merged_row(parts)
    for lab in R.LABELS:
        for var in ("full", "nuclear"):
            ra, rb = one["rows"][var][lab], two["rows"][var][lab]
            assert math.isclose(ra["row"], rb["row"], rel_tol=1e-12)
            assert math.isclose(ra["row_plain"], rb["row_plain"], rel_tol=1e-12)
            # check D with these y holds to the order-3 quadrature's accuracy (its s_g part is that quadrature's
            # error, about 2e-3 here; PT1's y gives about 1e-2, and its transformed = plain gap at this crude order
            # is about 0.16, which is why it is not asserted; at Omega = 12, order 10 PT4's s_g part was 5e-8)
            f, g = two["forms"][var][lab], one["forms"][var][lab]
            assert f["checkD_sg_dev"] < 5e-2 and f["checkD_T_rel"] < 1e-4, (lab, var, f)
            # y-free numbers: the same up to the order of addition (checkB_dev is a rounding-level difference)
            assert f["checkC_rel"] == pytest.approx(g["checkC_rel"], rel=1e-6)
            assert f["checkB_scale"] == pytest.approx(g["checkB_scale"], rel=1e-12)
            assert f["checkB_dev"] <= 1e-12 * f["checkB_scale"]
