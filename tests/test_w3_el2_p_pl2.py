"""W3 run 14: the reading functions of helium/w3/el2_p_pl2.py (P_L2 of 2^3P at production level): the
families named by options, the principal value of the low integral, the fits, and the stored rows.
No value of E_L2 of 2^3P is formed here and nothing is compared with a published number."""
import json
import pathlib
import sys

import mpmath as mp
import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import el2_p_pl2 as m  # noqa: E402

TRIAL = W3 / "el2_p_trial_rows"
ROWS = W3 / "el2_p_pl2_rows"


def _key(basis):
    return [(k, f.a, f.b, f.c, str(f.alpha), str(f.beta)) for k, f in basis]


def test_default_families_are_the_trial_rows_families():
    import el2_p_trial
    for cross in (False, True):
        new = m.families(4, m.LADDER[:6], cross=cross)
        old = el2_p_trial.families(4, m.LADDER[:6], cross=cross)
        assert {k: _key(v) for k, v in new.items()} == {k: _key(v) for k, v in old.items()}
    import pfam
    assert {k: v["contraction"] for k, v in pfam.FAMILIES.items()} == m.CONTRACTION


def test_each_option_enlarges_the_family_in_one_direction():
    rungs = m.LADDER[:4]
    base = m.families(4, rungs)
    bulk = m.families(4, [])
    n0 = {k: len(v) for k, v in base.items()}
    for kw in (dict(steep_omega=5), dict(amax=2), dict(cplus=1), dict(spectators=("5/2",)), dict(cross=True),
               dict(omega_family={"S": 6}), dict(omega_family={"Pe": 5}), dict(omega_family={"D": 5})):
        fam = m.families(4, rungs, **kw)
        for k in fam:
            keys = _key(fam[k])
            assert len(set(keys)) == len(keys)                      # no function twice
            assert set(_key(base[k])) <= set(keys)                  # the base family is inside
        grown = [k for k in fam if len(fam[k]) > n0[k]]
        if "omega_family" in kw:
            assert grown == list(kw["omega_family"])                # only the named family grows
            assert m.families(4, [], **kw)[grown[0]] != bulk[grown[0]]
        else:
            assert grown == ["S", "Pe", "D"]
            assert {k: _key(v) for k, v in m.families(4, [], **kw).items()} == {k: _key(v) for k, v in bulk.items()}
    # steep_omega moves only the steep sets; omega with steep_omega held moves only the bulk sets
    a = m.families(5, rungs, steep_omega=4)
    assert all(len(a[k]) - len(m.families(5, [])[k]) == n0[k] - len(bulk[k]) for k in a)


def _numerical_pv(om, K):
    """PV int_0^K k dk/(om + k) without the logarithm of the closed form: on a window symmetric about the pole
    k/(k - p) = 1 + p/(k - p), whose odd part has principal value zero; the rest is regular."""
    f = lambda k: k / (om + k)  # noqa: E731
    p = -om
    if not 0 < p < K:
        return mp.quad(f, mp.linspace(0, K, 9))
    h = min(p, K - p)
    out = mp.mpf(2) * h
    if p - h > 0:
        out += mp.quad(f, mp.linspace(0, p - h, 5))
    if p + h < K:
        out += mp.quad(f, [p + h, 2 * (p + h), 10 * (p + h), K] if K > 10 * (p + h) else [p + h, K])
    return out


@pytest.mark.parametrize("om", [-0.04207, -0.7, 0.03, 0.5, 40.0, 1e3, 1e8])
def test_pv_kernel_against_a_numerical_principal_value(om):
    mp.mp.dps = 30
    for K in (0.01, 0.03, 0.05, 0.5, 1.0, 300.0, 3000.0):
        if abs(K + om) < 1e-9:
            continue
        closed = float(m.pv_kernel(om, K))
        assert abs(closed - float(_numerical_pv(mp.mpf(om), mp.mpf(K)))) <= 5e-13 * max(K, 1.0), (om, K)


def _made_up_row():
    rng = np.random.default_rng(14)
    om = {"S": [-0.04207, 0.3, 2.0, 50.0, 4e3], "Pe": [1.4, 30.0, 900.0], "D": [0.08, 0.9, 20.0, 700.0, 6e4]}
    fam = {k: {"omegas": v, "alpha": list(rng.normal(size=len(v))), "beta": list(rng.normal(size=len(v))),
               "check1_b_quadrature_error": 1e-12, "check2_J_quadrature_b_relative": 1e-11} for k, v in om.items()}
    return {"s": 0.7, "families": fam, "kgrid": m.KGRID, "A2_own": 1.0}


def test_kp_and_low_integral_of_a_made_up_row():
    mp.mp.dps = 30
    row = _made_up_row()
    terms = [(o, a * b / (m.CONTRACTION[k] * 3 * row["s"])) for k, p in row["families"].items()
             for o, a, b in zip(p["omegas"], p["alpha"], p["beta"])]
    for k in (0.01, 1.0, 250.0):
        assert m.kp(row, k)[0] == pytest.approx(-k * sum(r / (o + k) for o, r in terms), rel=1e-13)
    for K in (0.03, 1.0, 300.0, 3000.0):
        want = -sum(r * _numerical_pv(mp.mpf(o), mp.mpf(K)) for o, r in terms)
        assert m.low_integral(row, K) == pytest.approx(float(want), rel=1e-11, abs=1e-11)
    # the pole: k P_N changes sign across k = 0.04207 and the principal value stays finite there
    assert m.kp(row, 0.04206)[0] * m.kp(row, 0.04208)[0] < 0
    assert abs(m.low_integral(row, 0.0420699) - m.low_integral(row, 0.0420701)) < 1e-3
    same = m.step(row, row)
    assert max(abs(v) for v in same["k_PL2"]) == 0 and all(v == 0 for v in same["E0"].values())
    assert m.checks(row) == (1e-12, 1e-11, None)


def test_fits_return_a_made_up_limit():
    E, p, q, s, mm = -3.25, 12.0, 40.0, -7.0, 0.004
    for grid in m.GRIDS.values():
        Ks = np.array(grid, float)
        x = Ks ** -0.5
        y = E - p * x - x**2 * (q + s * np.log(Ks))
        assert m.fit(Ks, y, "L")[0] == pytest.approx(E, abs=1e-8)
        assert m.fit(Ks, y + mm * Ks / 1000, "LW")[1] == pytest.approx([E, p, q, s, mm], rel=1e-5)
        yq = E - p * x - q * x**2 - s * x**3
        assert m.fit(Ks, yq, "Q")[0] == pytest.approx(E, abs=1e-8)
        assert m.fit(Ks, yq + mm * Ks / 1000, "QW")[0] == pytest.approx(E, abs=1e-6)
        assert max(abs(v) for v in m.fit(Ks, y, "L")[2]) < 1e-9


def test_constants_of_23P_and_bracket():
    c, cu = m.constants()
    a2 = json.loads((W3 / "el2_a2_g3_23P.json").read_text())["rules"]["A2"]
    d2 = json.loads((W3 / "el2_d2_23P.json").read_text())
    assert c == {"A2": a2["value"], "B2": d2["B2"]["value"], "C2": d2["C2"]["value"], "D2": d2["D2"]["value"]}
    assert all(0 < cu[k] < 1e-3 for k in c)
    K = 500.0
    assert m.bracket(c, K) == pytest.approx(c["A2"] * K + 2 * c["B2"] * K**0.5 + c["C2"] / 2 * np.log(K) ** 2
                                            + c["D2"] * np.log(K), rel=1e-15)


@pytest.mark.parametrize("name", sorted(p.name for p in list(TRIAL.glob("*.json")) + list(ROWS.glob("*.json"))))
def test_stored_rows_are_read_as_they_were_written(name):
    path = (TRIAL if (TRIAL / name).exists() else ROWS) / name
    row = json.loads(path.read_text())
    assert list(row["families"]) == ["S", "Pe", "D"]
    assert m.kp(row, row["kgrid"]) == pytest.approx(row["k_PL2"], rel=1e-11)
    om, r = m.poles(row)
    assert om.size == sum(p["N"] for p in row["families"].values())
    # one state below 2^3P: the 2^3S state, in the 3S^e family
    neg = {k: [o for o in p["omegas"] if o < 0] for k, p in row["families"].items()}
    assert len(neg["S"]) == 1 and neg["S"][0] == pytest.approx(-0.04207, abs=2e-5) and not neg["Pe"] and not neg["D"]
    assert abs(row["trk"] - 2) < 1e-5
    c1, c2, c3 = m.checks(row)
    if name in ("S6_O4_r6.json", "S6_O4_r11.json"):       # run 12's first two rows: no exact b yet
        assert (c1, c2, c3) == (None, None, None)
    else:
        assert c1 < 1e-9
    if row.get("driver") == "el2_p_pl2.py":
        assert c3 is not None and c3 < 1e-7
    else:
        assert c3 is None


def test_production_driver_reproduces_the_trial_row_of_the_same_basis():
    """S6_O4.json (el2_p_pl2.py, run 14) has the family of run 12's S6_O4_r11_xb.json (el2_p_trial.py)."""
    new = json.loads((ROWS / "S6_O4.json").read_text())
    old = json.loads((TRIAL / "S6_O4_r11_xb.json").read_text())
    assert new["rungs"] == old["rungs"] == m.LADDER and new["omega"] == old["omega"] == 4 and new["steep_omega"] == 4
    assert new["k_PL2"] == pytest.approx(old["k_PL2"], rel=1e-12)
    for fam in ("S", "Pe", "D"):
        a, b = new["families"][fam], old["families"][fam]
        assert a["N"] == b["N"]
        assert a["omegas"] == pytest.approx(b["omegas"], rel=1e-9, abs=1e-9)
        assert a["closure_ab"] == pytest.approx(b["closure_ab"], rel=1e-10)
        assert max(abs(v) for v in a["check3_J_spectrum_minus_solve_relative"]) < 1e-8
    for K in (300.0, 3000.0):
        assert m.low_integral(new, K) == pytest.approx(m.low_integral(old, K), rel=1e-12)
        assert abs(m.step(new, old)["E0"][int(K)]) < 1e-9
    assert all(abs(m.fitted_step(new, old, form, grid)) < 1e-7 for form, grid in m.FITS)


def test_fitted_step_is_the_fit_of_the_difference():
    row, base = _made_up_row(), _made_up_row()
    base["families"]["D"]["alpha"] = [1.01 * a for a in base["families"]["D"]["alpha"]]
    base["A2_own"] = 1.002
    for form, grid in m.FITS:
        Ks = np.array(m.GRIDS[grid], float)
        ya = np.array([m.PREF * m.low_integral(row, K) for K in Ks])
        yb = np.array([m.PREF * m.low_integral(base, K) for K in Ks])
        want = m.fit(Ks, ya, form)[0] - m.fit(Ks, yb, form)[0]
        assert m.fitted_step(row, base, form, grid) == pytest.approx(want, rel=1e-6, abs=1e-9)
        # each row's own A_2 in the bracket: a term linear in K, which a form with m K/1000 takes out whole
        own = m.fitted_step(row, base, form, grid, own=True)
        if form in ("LW", "QW"):
            assert own == pytest.approx(m.fitted_step(row, base, form, grid), abs=1e-7)
        else:
            assert own != pytest.approx(m.fitted_step(row, base, form, grid), abs=1e-7)


def test_state_scan_rows_and_their_guards():
    """Run 14's addendum (state_p_scan.py): the stored rows of the 2^3P state with a third exponent pair."""
    import state_p_scan
    files = sorted((W3 / "state_p_scan_rows").glob("*.json"))
    rows = {p.stem: json.loads(p.read_text()) for p in files}
    a2p = json.loads((W3 / "el2_a2_g3_23P.json").read_text())
    own6 = [r["A2"] for r in a2p["rows"] if r["omega"] == 6][0]          # rule A2P's row of the standard state
    std = rows["O6_standard"]
    assert std["N"] == 168 and len(std["sets"]) == 2 and std["A2_own"] == pytest.approx(own6, abs=5e-7)
    for name, r in rows.items():
        assert r["A2_own_minus_rule_A2P"] == pytest.approx(r["A2_own"] - state_p_scan.a2_value(), abs=1e-12)
        holds = abs(r["norm_rel"]) < 1e-7 and abs(r["T_minus_exact"]) < 1e-6
        assert holds == (name != "O8_5_2_2")          # the pair (5/2, 2) nearly repeats (5/2, 5/2): fails at Omega = 8
        if name != "O6_standard":
            assert len(r["sets"]) == 3 and r["N"] == {6: 252, 8: 495}[r["omega"]]
            assert r["E"] < std["E"]                   # a larger basis: a lower variational energy
    text = state_p_scan.table(files)
    assert text.count("\n") == len(files) + 4 and "(1,1)" in text
