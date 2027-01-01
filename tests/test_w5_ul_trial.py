"""Tests of the U_L trial tool (helium/w5/ul_trial_p.py) and its summaries (ul_trial_summary.py, W5 run 89;
ul_trial_po_summary.py, run 90). The tool
swaps two of PT1's functions while run 87's D^o tool runs a row; these tests check the new scalar's gradient, that
only family B's u_E changes, that PT1's functions come back, and (slow) that coef = 0 gives the unchanged tool's
row bit for bit. The committed scratch trials (three sets; without U_L, set B is run 87's committed trials and set C
rule PD1's committed rows) and their summary are read, not made again (over an hour of single-thread time).
Run 90: the same for PT1's own row (row_po): coef 0 gives pt.row's output bit for bit and U_L changes only the
'full' 3P^o row (slow); the three trial files against PT1's committed rows; the 3P^o summary and its readings."""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt_transformed_p as pt  # noqa: E402
import ul_trial_p as ul  # noqa: E402


def points(seed=1, n=7):
    rng = np.random.default_rng(seed)
    x1, x2 = rng.normal(size=(n, 3)), rng.normal(size=(n, 3))
    xr = x1 - x2
    return np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1), np.linalg.norm(xr, axis=1), x1, x2, xr


def test_scalar_gradient_by_finite_differences():
    a1, a2, a, x1, x2, xr = points()
    _, g = ul.scalars_ul(a1, a2, a, x1, x2, xr)[ul.SCALAR]
    h, worst = 1e-6, 0.0
    for p in range(6):
        d = np.zeros((x1.shape[0], 6))
        d[:, p] = h
        vals = []
        for s in (1, -1):
            y1, y2 = x1 + s * d[:, :3], x2 + s * d[:, 3:]
            yr = y1 - y2
            vals.append(ul.scalars_ul(np.linalg.norm(y1, axis=1), np.linalg.norm(y2, axis=1),
                                      np.linalg.norm(yr, axis=1), y1, y2, yr)[ul.SCALAR][0])
        worst = max(worst, float(np.max(np.abs((vals[0] - vals[1]) / (2 * h) - g[:, p]))))
    assert worst < 1e-8 * float(np.max(np.abs(g)))


def test_scalar_is_pt1s_plus_the_log_term():
    """The new scalar is PT1's w/(2r) plus coef w ln(r/(1 + r)); at coef = 0 it is PT1's exactly; PT1's own scalars are
    unchanged."""
    a1, a2, a, x1, x2, xr = points(2)
    base = pt.scalars(a1, a2, a, x1, x2, xr)
    new = ul.scalars_ul(a1, a2, a, x1, x2, xr)
    assert set(new) == set(base) | {ul.SCALAR}
    assert all(np.array_equal(new[k][0], base[k][0]) and np.array_equal(new[k][1], base[k][1]) for k in base)
    w = 4 * a1**2 * a2**2 / (a1**2 + a2**2) ** 2
    assert np.allclose(new[ul.SCALAR][0], w / (2 * a) + w * np.log(a / (1 + a)) / 12, rtol=1e-14, atol=0)
    zero = ul.scalars_ul(a1, a2, a, x1, x2, xr, coef=0.0)[ul.SCALAR]
    assert np.array_equal(zero[0], base["w/2r"][0]) and np.array_equal(zero[1], base["w/2r"][1])
    assert ul.COEF == 1.0 / 12.0


def test_terms_change_only_family_b_u_e():
    for fam in ("B", "C"):
        assert ul.terms_ul(fam, "src") == pt.terms(fam, "src")
        new, old = ul.terms_ul(fam, "u"), pt.terms(fam, "u")
        assert new["N"] == old["N"]
        if fam == "B":
            assert old["E"] == [("r", "g12", "w/2r", 1.0)] and new["E"] == [("r", "g12", ul.SCALAR, 1.0)]
        else:
            assert new["E"] == old["E"] == []


def test_installed_swaps_and_restores_pt1s_functions():
    before = (pt.scalars, pt.terms)
    with ul.installed():
        assert pt.terms is ul.terms_ul and pt.scalars is not before[0]
        assert ul.SCALAR in pt.scalars(*points(3))
    assert (pt.scalars, pt.terms) == before
    with pytest.raises(RuntimeError):
        with ul.installed(0.0):
            raise RuntimeError("inside")
    assert (pt.scalars, pt.terms) == before


@pytest.mark.slow  # two rows at (2, 2, 4), about 30 s
def test_coef_zero_row_is_the_unchanged_tool():
    import do_transformed_p as do
    a, b = ul.row(2, 2, n=4, coef=0.0), do.row(2, 2, n=4)
    assert a["variant"] == {"U_L": False, "coef": 0.0, "tool": "ul_trial_p.py on do_transformed_p.row"}

    def strip(d):
        return {k: v for k, v in d.items() if not k.startswith("seconds") and k != "variant"}

    assert json.dumps(strip(a), default=float) == json.dumps(strip(b), default=float)
    assert (pt.scalars, pt.terms) == (ul._SCALARS, ul._TERMS)


# Set A is at quadrature order 6, where the state's norm comes out 2.2e-6 low (norm - 1 in every row of the set, the
# same with and without U_L, and in run 87's trial at that size); PD1's norm limit, 1e-6, is for order 8, so set A's
# limit here is 1e-5. Every other limit is PD1's for order 8 (pd1_do_rows_p.py checks (1) to (5)).
NORM_LIMIT = {"A": 1e-5, "B": 1e-6, "C": 1e-6}
SETS = {"A": (4, (3, 4, 5), 6, "ul_trials/plain_O4_D{d}_n6.json"),
        "B": (6, (4, 5, 6), 8, "do_trials/do_O6_D{d}_n8.json"),
        "C": (10, (4, 5, 6), 8, "pd1_rows/pd1_O10_D{d}_n8.json")}


def load(rel):
    return json.loads((W5 / rel).read_text())


@pytest.mark.parametrize("key", sorted(SETS))
def test_committed_trials(key):
    """The trial files of each set: their variant and size; the tool's checks within PD1's limits for order 8 (set
    A's norm: see NORM_LIMIT); the 1D^o rows and the plain 3D^o rows the same in both variants (U_L changes only family B's u_E); set B's
    rows without U_L are run 87's committed trials and set C's rule PD1's committed rows (no variant key: run 87's
    tool itself)."""
    o, ds, n, plain = SETS[key]
    for d in ds:
        u, p = load(f"ul_trials/ul_O{o}_D{d}_n{n}.json"), load(plain.format(d=d))
        assert u["variant"] == {"U_L": True, "coef": 1.0 / 12.0, "tool": "ul_trial_p.py on do_transformed_p.row"}
        if key == "A":
            assert p["variant"] == {"U_L": False, "coef": 0.0, "tool": "ul_trial_p.py on do_transformed_p.row"}
        else:
            assert "variant" not in p and p["rule"] == ("log" if key == "B" else "PD1")
        for r in (u, p):
            assert (r["omega"], r["omega_d"], r["quadrature_n"], r["chunk"]) == (o, d, n, 1500)
            assert r["check_b"] is True and r["y_default"] is True and r["noise_eps"] == 1e-13
            assert r.get("quadrature_rule", r["rule"]) == "log" and r["state"] == "2^3P"
            assert abs(r["norm_ratio"] - 1) <= NORM_LIMIT[key] and r["checkA_rel"] <= 1e-12
            for lb in ("3Do", "1Do"):
                f = r["forms"][lb]
                assert f["checkB_dev"] <= 1e-10 * f["checkB_scale"]
                assert f["checkC_rel"] <= 1e-3 and f["checkD_sg_dev"] <= 1e-4 and f["checkD_T_rel"] <= 1e-3
        for k in ("row", "row_plain", "row_noise"):
            assert u["rows"]["1Do"][k] == pytest.approx(p["rows"]["1Do"][k], rel=1e-12, abs=0)
        assert u["rows"]["3Do"]["row_plain"] == pytest.approx(p["rows"]["3Do"]["row_plain"], rel=1e-12, abs=0)
        assert u["forms"]["3Do"]["T"][0][0] == pytest.approx(p["forms"]["3Do"]["T"][0][0], rel=1e-12, abs=0)
        assert abs(u["rows"]["3Do"]["row"] - p["rows"]["3Do"]["row"]) > 1e-6 * abs(p["rows"]["3Do"]["row"])


def test_summary_reproduces_committed_files(tmp_path, monkeypatch):
    import ul_trial_summary as S
    shutil.copytree(W5 / "ul_trials", tmp_path / "ul_trials")
    for rel in S.KNOWN:
        (tmp_path / rel).parent.mkdir(exist_ok=True)
        shutil.copy(W5 / rel, tmp_path / rel)
    monkeypatch.setattr(S, "HERE", tmp_path)
    S.main()
    for name in ("ul_trial_summary.json", "ul_trial_summary_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_summary_refuses_a_changed_run87_trial(tmp_path, monkeypatch):
    import ul_trial_summary as S
    shutil.copytree(W5 / "ul_trials", tmp_path / "ul_trials")
    for rel in S.KNOWN:
        (tmp_path / rel).parent.mkdir(exist_ok=True)
        shutil.copy(W5 / rel, tmp_path / rel)
    bad = tmp_path / "do_trials" / "do_O6_D5_n8.json"
    bad.write_text(bad.read_text().replace('"omega": 6', '"omega": 6 ', 1))
    monkeypatch.setattr(S, "HERE", tmp_path)
    with pytest.raises(SystemExit, match="do_O6_D5_n8.json"):
        S.main()
    assert not (tmp_path / "ul_trial_summary.json").exists()


def test_summary_readings():
    """The committed summary: U_L cuts each T(E, E) step and each row step (ratio below 1) in both sets, and set A's
    trial without U_L at Omega_D = 3 repeats run 87's."""
    s = load("ul_trial_summary.json")
    assert sorted(s["sets"]) == ["A", "B", "C"] and s["setA_without_at_D3_repeats_run87_trial_bit_for_bit"] is True
    for rec in s["sets"].values():
        assert rec["same_plain_3Do_rows"] or rec["max_rel_diff_of_those_rows"] <= 1e-12
        for r in rec["step_with_over_without"].values():
            assert all(0 < x < 1 for x in r)
        assert rec["with"]["series"]["T(N,N) transformed"]["values"] == pytest.approx(
            rec["without"]["series"]["T(N,N) transformed"]["values"], rel=1e-12, abs=0)


# Run 90: the same trial on PT1's own row (the 3P^o (Q_B) and 1P^o (Q_C) rows), ul_trial_p.row_po, and its summary
# (ul_trial_po_summary.py). Without U_L: rule PT1's committed production rows at Omega = 6, 8, 10, order 8. Limits are
# PT1's (pt1_spin_rows_p.py checks (1) to (5), for order 8).
PO_OMEGAS = (6, 8, 10)


@pytest.mark.slow  # three rows at (2, 3), about 10 s
def test_row_po_coef_zero_is_pt1s_row_and_u_l_changes_only_the_full_3po_row():
    quiet = lambda *a, **k: None  # noqa: E731
    a, b, c = ul.row_po(2, n=3, coef=0.0, log=quiet), pt.row(2, n=3, log=quiet), ul.row_po(2, n=3, log=quiet)
    assert a["variant"] == {"U_L": False, "coef": 0.0, "tool": "ul_trial_p.py on pt_transformed_p.row"}
    assert c["variant"] == {"U_L": True, "coef": 1.0 / 12.0, "tool": "ul_trial_p.py on pt_transformed_p.row"}

    def strip(d):
        return {k: v for k, v in d.items() if not k.startswith("seconds") and k != "variant"}

    assert json.dumps(strip(a), default=float) == json.dumps(strip(b), default=float)
    assert (pt.scalars, pt.terms) == (ul._SCALARS, ul._TERMS)
    for var in ("full", "nuclear"):
        for fam in ("3Po", "1Po"):
            same = c["rows"][var][fam] == b["rows"][var][fam]
            assert same is not (var == "full" and fam == "3Po"), (var, fam)
    assert c["forms"]["full"]["3Po"]["T"][0][0] == b["forms"]["full"]["3Po"]["T"][0][0]
    assert c["forms"]["full"]["3Po"]["T"][1][1] != b["forms"]["full"]["3Po"]["T"][1][1]


@pytest.mark.parametrize("omega", PO_OMEGAS)
def test_committed_po_trials(omega):
    """Each trial file: its variant, size and settings (PT1's); the checks within PT1's limits for order 8; the
    numbers U_L must not change equal to PT1's committed row's; the 'full' 3P^o row changed."""
    u, p = load(f"ul_trials_po/ul_po_O{omega}_n8.json"), load(f"pt1_rows/pt1_O{omega}_n8.json")
    assert u["variant"] == {"U_L": True, "coef": 1.0 / 12.0, "tool": "ul_trial_p.py on pt_transformed_p.row"}
    assert "variant" not in p and p["rule"] == "PT1" and u["rule"] == "log"
    for r in (u, p):
        assert (r["omega"], r["quadrature_n"], r["chunk"], r["noise_eps"], r["check_b"]) == (omega, 8, 1500, 1e-13, True)
        assert r["state"] == "2^3P" and abs(r["norm_ratio"] - 1) <= 1e-6
        assert r["checkA_dev"] <= 1e-12 * r["checkA_scale"]
        for var in ("full", "nuclear"):
            for fam in ("3Po", "1Po"):
                f = r["forms"][var][fam]
                assert f["checkB_dev"] <= 1e-10 * f["checkB_scale"]
                assert f["checkC_rel"] <= 1e-3 and f["checkD_sg_dev"] <= 1e-4 and f["checkD_T_rel"] <= 1e-3
    assert (u["N"], u["E"]) == (p["N"], p["E"])
    for var, fam in (("full", "1Po"), ("nuclear", "1Po"), ("nuclear", "3Po")):
        for k in ("row", "row_plain"):
            assert u["rows"][var][fam][k] == pytest.approx(p["rows"][var][fam][k], rel=1e-12, abs=0)
    assert u["rows"]["full"]["3Po"]["row_plain"] == pytest.approx(p["rows"]["full"]["3Po"]["row_plain"], rel=1e-12)
    assert u["forms"]["full"]["3Po"]["T"][0][0] == pytest.approx(p["forms"]["full"]["3Po"]["T"][0][0], rel=1e-12)
    assert abs(u["rows"]["full"]["3Po"]["row"] - p["rows"]["full"]["3Po"]["row"]) > 1e-6 * abs(
        p["rows"]["full"]["3Po"]["row"])


def _po_copy(tmp_path):
    import ul_trial_po_summary as S
    shutil.copytree(W5 / "ul_trials_po", tmp_path / "ul_trials_po")
    for rel in S.KNOWN:
        (tmp_path / rel).parent.mkdir(exist_ok=True)
        shutil.copy(W5 / rel, tmp_path / rel)
    return S


def test_po_summary_reproduces_committed_files(tmp_path, monkeypatch):
    S = _po_copy(tmp_path)
    monkeypatch.setattr(S, "HERE", tmp_path)
    S.main()
    for name in ("ul_trial_po_summary.json", "ul_trial_po_summary_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_po_summary_refuses_a_changed_pt1_row(tmp_path, monkeypatch):
    S = _po_copy(tmp_path)
    bad = tmp_path / "pt1_rows" / "pt1_O8_n8.json"
    bad.write_text(bad.read_text().replace('"omega": 8', '"omega": 8 ', 1))
    monkeypatch.setattr(S, "HERE", tmp_path)
    with pytest.raises(SystemExit, match="pt1_O8_n8.json"):
        S.main()
    assert not (tmp_path / "ul_trial_po_summary.json").exists()


def test_po_summary_readings():
    """The committed 3P^o summary: the 24 numbers U_L must not change are PT1's bit for bit; U_L cuts each step of
    T(E, E) and of the row (ratio below 1), the second step less than the first; T(N, N) is the same."""
    s = load("ul_trial_po_summary.json")
    assert s["omega"] == list(PO_OMEGAS) and s["order"] == 8
    assert s["unchanged_bit_for_bit"] is True and s["unchanged_count"] == 24
    for r in s["step_with_over_without"].values():
        assert 0 < r[0] < r[1] < 1
    assert s["with"]["series"]["T(N,N) transformed"] == s["without"]["series"]["T(N,N) transformed"]
    w, wo = s["with"]["series"]["3Po row transformed"], s["without"]["series"]["3Po row transformed"]
    assert w["rho"] > wo["rho"]
