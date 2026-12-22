"""W3 run 23: rule E3P (helium/w3/el3_p_rule.py) for E_L3 of 2^3P. The rule's functions are tested on rows that
are NOT rows of 2^3P: made-up rows and chains (a known change of the fitted limit and every term of u must be
returned, and every guard must fire), and a stored pair of 2^3S rows rewritten in the layout of el3_p_pl3.py (rule
E3b's tested estimator must be returned; marked slow, it needs the exact He+ tail). The tests of the stored
chains and rows at the end read files of runs 17 to 23 and form differences of rows only: no E0(K), no fit of a
2^3P row and no value of E_L3 of 2^3P is formed by this file."""
import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
sys.path.insert(0, str(W3))
import el2_p_pl2  # noqa: E402
import el3_p_pl3 as drv  # noqa: E402
import el3_p_rule as rule  # noqa: E402
import el3_tail  # noqa: E402

C = {"A3": -47.45, "B3": 357.95, "C3": -506.22, "D3": 1121.2, "G3": -0.065, "F3": 2.08}
CU = {"A3": 1.4e-4, "B3": 6e-7, "C3": 9e-7, "D3": 1.7e-3, "G3": 3e-5, "F3": 1e-12}
BASE = {"Po": [(3e-8, -1e-14), (0.9, -0.2), (40.0, -1.1)], "Do": [(0.7, -0.3), (55.0, -2.0)], "Fo": [(0.4, -0.5), (70.0, -3.0)],
        "Se": [(-0.042065, 0.0), (1.3, 0.4), (30.0, -9.0)], "Pe": [(1.4, 0.1), (25.0, -6.0)], "De": [(0.08, -0.2), (90.0, -25.0)]}


@pytest.fixture
def cheap_tail(monkeypatch):
    """Stand-ins for the exact He+ functions (each real call takes a second): any smooth functions do for tests
    that compare the rule's bookkeeping with the same formula written out here."""
    monkeypatch.setattr(el3_tail, "t_hydrogen", lambda K, order=40: -4000.0 / math.sqrt(K) + 900.0 * math.log(K) / K)
    monkeypatch.setattr(el3_tail, "w_hydrogen", lambda k: -3500.0 / k**1.5)
    monkeypatch.setattr(el3_tail, "_kpt_h", lambda k, prec=192: -48.0 + 362.0 / math.sqrt(k) - 512.0 * math.log(k) / k + 1134.0 / k)


def _extra(name, fam):
    """The one extra pole of the made-up row `name` in the family `fam`: (omega, weight), fixed by the names."""
    i = sum(map(ord, name + fam)) % 97
    w = 1e-6 * (1 + i % 7)
    return (0.5 + 0.37 * i, -w if fam in drv.ODD or i % 2 else w)


def _part(name, fam, n, noise=None):
    poles = BASE[fam] + [_extra(name, fam)]
    om, W = [p[0] for p in poles], [p[1] for p in poles]
    part = {"N": n, "omegas": om, "check3_spectrum_minus_solve_relative": [1e-9, -2e-9, 1e-10], "orthonormality": 1e-130,
            "negative_omegas": sum(o < 0 for o in om), "lowest_omega": min(om)}
    if fam in drv.ODD:
        sg = [math.sqrt(-w / 0.3) for w in W]
        part.update(sigma=sg, tau=[0.0] * len(sg), closure={"tt": 0.0, "tS": 0.0, "SS": sum(s * s for s in sg)})
        if fam == "Po":
            part["reference"] = {"index": 0, "omega": om[0], "overlap": 0.99999998, "weight_SS": sg[0] ** 2, "W": W[0]}
    else:
        part.update(alpha_u=[w / 0.2 for w in W], alpha_v=[1.0] * len(W), alpha_w=[0.0] * len(W), beta_d=[0.0] * len(W),
                    closure={"wd": 0.0, "wv": 0.0, "uv": sum(w / 0.2 for w in W)}, trk=2 / 3,
                    check1_d_quadrature_error=1e-11, check2_J_quadrature_d_relative=1e-10)
    if noise is not None:
        part["noise"] = {"rms": {"fitted_LW_G9": noise, "kPt": [1e-9]}}
    return part


def _row(name, fams, omega_s=6, noise=None, value_shape=True):
    row = {"label": "made up", "omega_s": omega_s, "N_state": rule.STATE_N[omega_s], "omega": 3, "omega_family": {},
           "rungs": rule.LADDER, "spectators": list(drv.SPECTATORS), "order": 8, "plain_rule": False, "points": 2524592,
           "norm_check": 2e-12, "L2": 2.0, "split_error": 3e-16, "moments": {"A3": -47.45},
           "rung_spec": {f: rule.RUNG_SPEC[f] for f in fams}, "bulk_spec": {f: rule.BULK_SPEC[f] for f in fams if f in rule.BULK_SPEC},
           "families": {f: _part(name, f, rule.SIZES[f] if value_shape else 100, noise) for f in fams}}
    return row


def _rows():
    """Every row the rule names, made up: V's and W's parts in the value's shape, the others as partial rows."""
    rows = {}
    for parts, omega_s, noise in ((rule.V_PARTS, 12, 1e-6), (rule.W_PARTS, 10, None)):
        for name, fams in parts:
            # a part may hold more families than the rule takes from it (S10_SePeDe_pp35_T4 holds Se as well)
            held = ("Se", "Pe", "De") if name == "S10_SePeDe_pp35_T4" else fams
            rows[name] = _row(name, held, omega_s, noise)
    need = {}
    for _, fam, row, base in rule.DIRECTIONS + rule.ORDER:
        need.setdefault(row, set()).add(fam)
        need.setdefault(base, set()).add(fam)
    for name, fams in need.items():
        rows[name] = _row(name, sorted(fams), 6, value_shape=False)
    return rows


def _chains(folder):
    """The chain files the rule names, made up: geometric steps (ratio 0.8) for the tails, fixed cuts elsewhere."""
    files = {}
    for fam, items in rule.TAILS.items():
        for name, text in items:
            fitted = list(np.cumsum(MADE_UP_STEPS))
            cuts = [{"value": 4 + i, "fitted_LW_G9": float(f), "read": True} for i, f in enumerate(fitted)]
            cuts += [{"value": 19, "fitted_LW_G9": 9.9, "read": False}]          # a cut the guard does not read
            files.setdefault(name, {})[text] = cuts
    for fam, (full, capped) in rule.CAPS.items():
        for k, (name, text, power) in enumerate((full, capped)):
            have = files.setdefault(name, {}).setdefault(text, [])
            if not any(x["value"] == power for x in have):
                have.append({"value": power, "fitted_LW_G9": 0.01 + 0.001 * k, "read": True})
    for fam, (name, texts, first) in rule.EVEN.items():
        for j, text in enumerate(texts):
            files.setdefault(name, {})[text] = [{"value": v, "fitted_LW_G9": 1e-4 * (j - 1) + 1e-5 * (v - 12) * (-1) ** v, "read": v < 12}
                                                 for v in range(4, 17)]
    for name, chains in files.items():
        (folder / f"{name}.json").write_text(json.dumps({"chains": [{"chain": t, "cuts": c} for t, c in chains.items()]}))
    return files


def _fit_of_poles(poles, form="LW", grid="G9"):
    """The fitted limit of (2/3 pi) sum_n W_n PV int_0^K k dk/(omega_n + k) alone: what a set of poles adds to est."""
    Ks = rule.GRIDS[grid]
    return el2_p_pl2.fit(Ks, [drv.PREF * sum(w * float(drv.pv_kernel(o, K)) for o, w in poles) for K in Ks], form)[0]


def _tail_by_hand(steps, powers):
    """The rule's law for term (d), written out again: the largest of the geometric guess from the last four
    steps, the power law's from the first and last of them (if its sum is finite), the geometric guess from the
    last six, and twice the last step."""
    s, n = steps[-4:], powers[-4:]
    r4 = (s[-1] / s[0]) ** (1 / 3)
    q = math.log(s[0] / s[-1]) / math.log(n[-1] / n[0])
    r6 = (steps[-1] / steps[-6]) ** (1 / 5)
    guesses = [s[-1] * r4 / (1 - r4), s[-1] * r6 / (1 - r6), 2 * s[-1]]
    if q > 1:
        guesses.append(s[-1] * n[-1] ** q * (n[-1] + 0.5) ** (1 - q) / (q - 1))
    return max(guesses)


MADE_UP_STEPS = [1e-3 * 0.8**i for i in range(15)]               # the tails' made-up chains: total powers 4 to 18


def _cap_difference(files, fam):
    """Term (d') read from the made-up chains themselves: the cut of the fuller chain minus the capped one's."""
    (n1, t1, p1), (n2, t2, p2) = rule.CAPS[fam]
    at = lambda n, t, p: next(x["fitted_LW_G9"] for x in files[n][t] if x["value"] == p)  # noqa: E731
    return at(n1, t1, p1) - at(n2, t2, p2)


def _whole_poles(parts):
    return [p for name, fams in parts for f in fams for p in BASE[f] + [_extra(name, f)]]


# ------------------------------------------------------------------------------------------------
# The pieces
# ------------------------------------------------------------------------------------------------
def test_tail_of_geometric_and_of_power_law_steps():
    steps = [2e-3 * 0.85**i for i in range(10)]
    t = rule.tail(list(range(4, 14)), list(np.cumsum(steps)))
    exact = steps[-1] * 0.85 / 0.15
    assert t["G4"] == pytest.approx(exact, rel=1e-9) and t["G6"] == pytest.approx(exact, rel=1e-9)
    assert t["ratio4"] == pytest.approx(0.85) and t["read_to"] == 13 and t["last_step"] == pytest.approx(steps[-1])
    assert t["tail"] == pytest.approx(_tail_by_hand(steps, list(range(4, 14))), rel=1e-12)
    # steps that fall like n^-2: the power law's guess is the sum of the steps beyond the last one, to 1 per cent,
    # and it is larger than the geometric guess, so it is the tail
    powers = list(range(4, 19))
    steps = [n**-2.0 for n in powers]
    t = rule.tail(powers, list(np.cumsum(steps)))
    beyond = sum(n**-2.0 for n in range(19, 200000)) + 1 / 200000
    assert t["exponent4"] == pytest.approx(2.0, abs=1e-9) and t["P4"] == pytest.approx(beyond, rel=0.01)
    assert t["tail"] == t["P4"] > t["G4"] > 0
    # steps that fall more slowly than 1/n have no finite sum: the power law is left out, not taken as infinite
    steps = [n**-0.7 for n in powers]
    t = rule.tail(powers, list(np.cumsum(steps)))
    assert t["P4"] is None and t["tail"] == max(t["G4"], t["G6"], 2 * steps[-1])
    # a tail is not guessed from steps of both signs, or from fewer than six
    with pytest.raises(ValueError):
        rule.tail([4, 5, 6, 7, 8, 9], [1.0, 2.0, 1.5, 2.5, 3.0, 3.5])
    with pytest.raises(ValueError):
        rule.tail([4, 5, 6], [1.0, 2.0, 3.0])


def test_chain_terms_read_only_what_the_guard_reads(tmp_path):
    files = _chains(tmp_path)
    name, text = rule.TAILS["Do"][0]
    t = rule.chain_tail(name, text, tmp_path)
    last = MADE_UP_STEPS[-1]
    assert t["read_to"] == 18 and t["G4"] == pytest.approx(last * 0.8 / 0.2, rel=1e-9)          # the cut at 19 is not read
    assert t["tail"] == pytest.approx(_tail_by_hand(MADE_UP_STEPS, list(range(4, 19))), rel=1e-12) and t["tail"] == t["P4"]
    with pytest.raises(ValueError):
        rule.cut_at(name, text, 19, tmp_path)
    full, capped = rule.CAPS["Po"]
    assert rule.cut_at(*full, folder=tmp_path) - rule.cut_at(*capped, folder=tmp_path) == pytest.approx(_cap_difference(files, "Po"))
    fam = "Pe"
    name, texts, first = rule.EVEN[fam]
    late = [x["fitted_LW_G9"] for t_ in texts for x in files[name][t_] if x["value"] >= first]
    got = rule.even_scatter(name, texts, first, tmp_path)
    assert got["cuts"] == 21 and got["spread"] == pytest.approx(max(late) - min(late))
    assert got["term"] == max(got["spread"], got["largest"]) and got["largest"] == pytest.approx(max(map(abs, late)))


def test_assemble_takes_each_family_from_the_part_that_names_it():
    rows = _rows()
    W = rule.assemble(rows, rule.W_PARTS)
    assert list(W["families"]) == list(drv.ODD + drv.EVEN)
    assert W["families"]["Se"] is rows["S10_Se_pp35_T5"]["families"]["Se"]
    assert W["families"]["Pe"] is rows["S10_SePeDe_pp35_T4"]["families"]["Pe"]
    om, wts = drv.weights(W)
    want = sorted(_whole_poles(rule.W_PARTS))
    assert np.allclose(np.array(sorted(zip(om.tolist(), wts.tolist()))), np.array(want), rtol=1e-12, atol=1e-18)
    with pytest.raises(ValueError):
        rule.assemble(rows, rule.W_PARTS[1:])                       # Pe and De are not named
    with pytest.raises(ValueError):
        rule.assemble(rows, rule.W_PARTS + (("S10_Se_pp35_T5", ("Se",)),))


def test_rule_names_the_value_s_families_and_new_rows():
    # new: V's three rows, and the one row of a direction that did not exist at the push
    assert rule.NEW[:3] == ("S12_SePeDe_pp35_T5", "S12_PoDo_dp35_T4_b55_16a3b3", "S12_Fo_dp35_T4_b55_18a2b2")
    assert rule.NEW[3:] == rule.NEW_DIRECTION_ROWS == ("S6_Fo_dp35_T4_half",)
    assert set(rule.NEW_DIRECTION_ROWS) <= {n for d in rule.DIRECTIONS for n in d[2:]}
    assert sum(rule.SIZES.values()) == 3353
    # the families are those of NOTES.md 30i: the rules parse, and each bulk rule is on the pair (5/2, 5/2)
    for fam in drv.ODD + drv.EVEN:
        for text in rule.RUNG_SPEC[fam]:
            drv.parse_rung_rule(text)
    assert all(item[:2] == ["5/2", "5/2"] and drv.parse_rung_rule(item[2]) for items in rule.BULK_SPEC.values() for item in items)
    labels = [d[0] for d in rule.DIRECTIONS]
    assert len(set(labels)) == len(labels)
    for fam in drv.ODD + drv.EVEN:                                   # every family has every kind of direction
        mine = [lab for lab, f, _, _ in rule.DIRECTIONS if f == fam]
        for word in ("half steps", "third spectator", "bulk sets", "rungs", "top"):
            assert any(word in lab for lab in mine), (fam, word)
    assert not set(rule.NEW[:3]) & {n for d in rule.DIRECTIONS + rule.ORDER for n in d[2:]}
    assert not set(rule.NEW) & {n for d in rule.ORDER for n in d[2:]}


# ------------------------------------------------------------------------------------------------
# The rule on made-up rows
# ------------------------------------------------------------------------------------------------
def _apply(rows, tmp_path, monkeypatch, loose=True):
    if loose:                 # made-up poles are no response: G5 and G6 are tested on their own below
        monkeypatch.setitem(rule.LIMITS, "residual", 1e9)
        monkeypatch.setitem(rule.LIMITS, "delta", 1e9)
    return rule.apply_rule(rows, C, CU, chains=tmp_path)


def test_rule_on_made_up_rows(cheap_tail, tmp_path, monkeypatch):
    rows = _rows()
    files = _chains(tmp_path)
    res = _apply(rows, tmp_path, monkeypatch)
    assert "why" not in res, res.get("why")
    rho = el3_tail.rho(C["B3"])
    Ks = rule.GRIDS["G9"]
    rest = el2_p_pl2.fit(Ks, [drv.PREF * (-rule.bracket(C, K) + rho * el3_tail.t_hydrogen(K)) for K in Ks], "LW")[0]
    v, w = _fit_of_poles(_whole_poles(rule.V_PARTS)), _fit_of_poles(_whole_poles(rule.W_PARTS))
    assert res["value"] == res["est_V"] == pytest.approx(rest + v, abs=1e-6)
    assert res["est_W"] == pytest.approx(rest + w, abs=1e-6)
    b = res["budget"]
    assert res["u"] == pytest.approx(sum(b.values()), rel=1e-12)
    assert b["(a) the state"] == pytest.approx(2 * abs(v - w), abs=1e-7)
    for label, fam, row, base in rule.DIRECTIONS:
        want = _fit_of_poles([_extra(row, fam)]) - _fit_of_poles([_extra(base, fam)])
        assert res["steps_signed"][label] == pytest.approx(want, abs=1e-9)
        assert b["(b) " + label] == pytest.approx(2 * abs(want), abs=2e-9)
    for label, fam, row, base in rule.ORDER:
        want = _fit_of_poles([_extra(row, fam)]) - _fit_of_poles([_extra(base, fam)])
        assert b["(c) " + label] == pytest.approx(abs(want), abs=1e-9)
    by_hand = _tail_by_hand(MADE_UP_STEPS, list(range(4, 19)))
    for fam in rule.TAILS:
        assert b[f"(d) {fam}: the second pair beyond the last power read"] == pytest.approx(by_hand, rel=1e-12)
        assert _cap_difference(files, fam) != 0
        assert b[f"(d') {fam}: outside the caps"] == pytest.approx(2 * abs(_cap_difference(files, fam)), rel=1e-12)
    for fam in drv.EVEN:
        assert b[f"(e) {fam}: the functions of the second pair"] == res["even_scatter"][fam]["term"] > 0
    forms = res["forms"]
    assert list(forms) == ["LW on G9", "QW on G9", "LW on M", "LW on hi", "LW on wide"]
    assert forms["LW on G9"] == res["value"]
    assert b["(f) forms and grids"] == pytest.approx(max(forms.values()) - min(forms.values()), rel=1e-12)
    # with the linear term a constant in kPt drops out: A_3 does not enter, and the constants' term is B, C, D's
    V = rule.assemble(rows, rule.V_PARTS)
    assert rule.est(V, rule.moved(C, "A3", 1e-3)) == pytest.approx(res["value"], abs=1e-6)
    assert b["(g) constants"] == pytest.approx(sum(abs(rule.est(V, rule.moved(C, n, CU[n])) - res["value"]) for n in ("B3", "C3", "D3")), abs=1e-6)
    assert b["(h) E_L3(He+)"] == pytest.approx(rho * 1e-12, rel=1e-6)
    assert b["(n) the noise of the source vectors"] == pytest.approx(6e-6)
    cal = json.loads((W3 / "el3_p_estimator_test.json").read_text())
    kappa = max(abs(r["LW on G9 minus exact"] / r["LW on G9 p"]) for r in cal.values())
    p = res["fit_LW_on_G9"]["coefficients E, p, q, s, m"][1]
    assert b["(t) estimator on the exactly known case"] == pytest.approx(kappa * max(abs(p), 10.0), rel=1e-12)
    assert len(b) == 1 + len(rule.DIRECTIONS) + len(rule.ORDER) + 3 + 3 + 3 + 5
    assert res["G6_delta_at_300_1000_3000"] == pytest.approx(
        [k * (float(drv.kpt(V, [k])[0]) - float(drv.asymptote(C, [k])[0]) - rho * el3_tail.w_hydrogen(k)) for k in rule.DELTA_KS])


def test_exact_case_term_grows_with_the_rows_own_p():
    """Run 15's lesson: the term is not read at a fixed small case. The stored cases span |p| from 2 to 38, the
    error of LW on G9 is proportional to p on all of them, and the rule multiplies by the row's own p."""
    cal = json.loads((W3 / "el3_p_estimator_test.json").read_text())
    ps = sorted(abs(r["LW on G9 p"]) for r in cal.values())
    assert ps[0] < 2.0 and ps[-1] > 30.0 and len(ps) == 8
    ratios = [r["LW on G9 minus exact"] / r["LW on G9 p"] for r in cal.values()]
    assert max(ratios) < 0 and min(ratios) / max(ratios) < 1.03           # one sign, one size: -1.45e-4 to -1.47e-4
    assert max(map(abs, ratios)) == pytest.approx(1.47e-4, rel=0.01)
    for r in cal.values():                                                 # no weight is missing: m is small
        assert abs(r["LW on G9 m"]) < 4e-4 and r["LW on G9 largest residual"] < 2e-5
        assert r["spread of the rule's five estimates"] == pytest.approx(5.05e-4 * abs(r["LW on G9 p"]), rel=0.02)


def _spoil(rows, name, fam, **change):
    rows[name]["families"][fam].update(change)


@pytest.mark.parametrize("guard, change", [
    ("G1 or G3", lambda r: r["S6_Se_pp35_T5"].update(norm_check=3e-9)),
    ("G1 or G3", lambda r: _spoil(r, "S6_De_r2", "De", check2_J_quadrature_d_relative=4.6e-4)),
    ("G1 or G3", lambda r: _spoil(r, "S12_Fo_dp35_T4_b55_18a2b2", "Fo", check3_spectrum_minus_solve_relative=[2e-7, 0.0, 0.0])),
    ("G1 or G3", lambda r: r["S10_Fo_dp35_T4_b55_18a2b2"]["families"]["Fo"].pop("check3_spectrum_minus_solve_relative")),
    ("G1 or G3", lambda r: r["S10_Se_pp35_T5"]["families"]["Se"]["omegas"].__setitem__(0, -0.0431)),
    ("G1 or G3", lambda r: r["S6_Do_dp35_T4"]["families"]["Do"]["omegas"].__setitem__(0, -0.5)),
    ("G1 or G3", lambda r: r["S12_PoDo_dp35_T4_b55_16a3b3"]["families"]["Po"]["omegas"].__setitem__(1, -0.013)),
    ("G2", lambda r: r["S12_SePeDe_pp35_T5"]["families"]["Pe"].pop("noise")),
    ("G2", lambda r: _spoil(r, "S12_Fo_dp35_T4_b55_18a2b2", "Fo", noise={"rms": {"fitted_LW_G9": 2e-4, "kPt": [1e-7]}})),
    ("G4", lambda r: r["S12_PoDo_dp35_T4_b55_16a3b3"]["families"]["Po"]["reference"].update(overlap=0.9999)),
    ("G4", lambda r: r["S10_PoDo_dp35_T4_b55_16a3b3"]["families"]["Po"]["reference"].update(W=-1e-6)),
    ("G7", lambda r: r["S12_SePeDe_pp35_T5"]["rung_spec"].update(Se=["any:any:2", "dk:3/5:4:any:2"])),
    ("G7", lambda r: r["S12_Fo_dp35_T4_b55_18a2b2"].update(omega=4)),
    ("G7", lambda r: r["S12_PoDo_dp35_T4_b55_16a3b3"].update(omega_s=10, N_state=572)),
    ("G7", lambda r: _spoil(r, "S10_PoDo_dp35_T4_b55_16a3b3", "Do", N=397)),
])
def test_a_failed_guard_gives_no_value(cheap_tail, tmp_path, monkeypatch, guard, change):
    rows = _rows()
    _chains(tmp_path)
    change(rows)
    if guard == "G7" and rows["S12_PoDo_dp35_T4_b55_16a3b3"]["omega_s"] == 10:
        # a part at another state cannot even be put together with the others
        with pytest.raises(ValueError):
            _apply(rows, tmp_path, monkeypatch)
        return
    res = _apply(rows, tmp_path, monkeypatch)
    assert res["value"] is None and res["u"] is None and guard in res["why"], res.get("why")
    assert res["est_V"] is not None                 # the numbers are kept for the record; the rule gives none


def test_a_new_direction_row_that_fails_is_a_failed_measurement_not_a_failed_value(cheap_tail, tmp_path, monkeypatch):
    rows = _rows()
    _chains(tmp_path)
    good = _apply(rows, tmp_path, monkeypatch)
    label, fam, row, base = next(d for d in rule.DIRECTIONS if d[0].startswith("Fo: half steps"))
    _spoil(rows, row, fam, check3_spectrum_minus_solve_relative=[2e-7, 0.0, 0.0])
    # a row that was seen before the push: no value
    res = rule.apply_rule(rows, C, CU, chains=tmp_path, new_directions=())
    assert res["value"] is None and row in res["why"]["G1 or G3"]
    # a row that is new: the direction's term is twice the largest measured term of (b), and the value stands
    res = rule.apply_rule(rows, C, CU, chains=tmp_path, new_directions=(row,))
    b = res["budget"]
    others = {k: v for k, v in b.items() if k.startswith("(b) ") and k != "(b) " + label}
    assert "why" not in res and res["value"] == good["value"]
    assert len(others) == len(rule.DIRECTIONS) - 1 and b["(b) " + label] == 2 * max(others.values())
    assert all(b[k] == good["budget"][k] for k in b if k != "(b) " + label)
    assert res["u"] == pytest.approx(sum(b.values()), rel=1e-12) and res["u"] > good["u"]
    assert res["directions_not_measured"]["terms set to twice the largest measured term of (b)"] == [label]
    assert list(res["directions_not_measured"]["rows that failed G1 or G3"]) == [row]
    assert label not in res["steps_signed"] and good["directions_not_measured"]["rows that failed G1 or G3"] == {}
    # the same when it is the direction's base that is new and fails
    rows = _rows()
    _spoil(rows, base, fam, check3_spectrum_minus_solve_relative=[2e-7, 0.0, 0.0])
    res = rule.apply_rule(rows, C, CU, chains=tmp_path, new_directions=(base,))
    hit = [d[0] for d in rule.DIRECTIONS if base in d[2:]]
    assert "why" not in res and res["directions_not_measured"]["terms set to twice the largest measured term of (b)"] == hit
    # the allowance is for rows of directions only: a part of V or W named there still gives no value
    name = "S10_Se_pp35_T5"
    rows = _rows()
    rows[name]["families"]["Se"]["omegas"][0] = -0.0431
    res = rule.apply_rule(rows, C, CU, chains=tmp_path, new_directions=(name,))
    assert res["value"] is None and name in res["why"]["G1 or G3"]


def test_a_negative_reference_state_is_allowed_only_at_the_state_itself(cheap_tail, tmp_path, monkeypatch):
    rows = _rows()
    _chains(tmp_path)
    part = rows["S6_Po_dp35_T4"]["families"]["Po"]
    part["omegas"][0] = -4.6e-9
    part["reference"]["omega"] = -4.6e-9
    assert rule.row_guards(rows["S6_Po_dp35_T4"]) == []            # run 19's case
    part["omegas"][0] = part["reference"]["omega"] = -2e-6
    assert rule.row_guards(rows["S6_Po_dp35_T4"]) == ["G3 Po"]


def test_residuals_and_the_test_of_the_constants_are_guards(cheap_tail, tmp_path, monkeypatch):
    rows = _rows()
    _chains(tmp_path)
    res = _apply(rows, tmp_path, monkeypatch, loose=False)          # made-up poles are no response: both fail
    assert res["value"] is None and {"G5", "G6"} <= set(res["why"])
    monkeypatch.setitem(rule.LIMITS, "residual", 1e9)
    res = _apply(rows, tmp_path, monkeypatch, loose=False)
    assert res["value"] is None and set(res["why"]) == {"G6"}


def test_a_missing_row_or_chain_gives_no_value(cheap_tail, tmp_path, monkeypatch):
    rows = _rows()
    _chains(tmp_path)
    del rows["S12_Fo_dp35_T4_b55_18a2b2"]
    res = _apply(rows, tmp_path, monkeypatch)
    assert res == {"value": None, "why": {"missing rows": ["S12_Fo_dp35_T4_b55_18a2b2"]}}
    rows = _rows()
    (tmp_path / "S6_Pe_b55_T16a4b4_guard.json").unlink()
    res = _apply(rows, tmp_path, monkeypatch)
    assert res["value"] is None and res["why"]["missing rows"] == ["chain S6_Pe_b55_T16a4b4_guard"]


# ------------------------------------------------------------------------------------------------
# The estimator against rule E3b's tested code, on a real response that is not 2^3P's
# ------------------------------------------------------------------------------------------------
@pytest.mark.slow
def test_estimator_is_rule_E3b_s_on_a_pair_of_2S_rows():
    """The whole 2^3S response (the pair of rule E3b's value at Omega_S = 8) written as the poles of one even
    family of a row of el3_p_pl3.py: est, the forms, the test of the constants and check C5 must be those of
    el3_rule.py and el3_rule_b.py, whose value was compared in run 7."""
    import el3_pl3
    import el3_rule
    import el3_rule_b
    prow = json.loads((W3 / "el3_pl3_rows" / "S8_P5_pb5.json").read_text())
    drow = json.loads((W3 / "el3_pl3_rows" / "S8_D7_r5_b6.json").read_text())
    pair = el3_pl3.weights(prow, drow)
    c, _ = el3_rule.load_constants()
    om, W = pair
    fake = {"families": {"De": {"omegas": om.tolist(), "alpha_u": (W / 0.2).tolist(), "alpha_v": [1.0] * om.size}}}
    assert rule.GRIDS["G9"] == el3_rule_b.G9 and rule.GRIDS["wide"] == el3_rule_b.WIDE
    for form, grid in rule.VARIANTS:
        assert rule.est(fake, c, form, grid) == pytest.approx(el3_rule_b.est(pair, c, grid, form), abs=1e-8)
    assert rule.e0(fake, 700, c) == pytest.approx(el3_rule.e0(pair, 700, c), abs=1e-10)
    for kw in ({}, {"drop_last": True}):
        got, want = rule.c5(fake, c, **kw), el3_rule.c5(pair, c, **kw)
        for k in "ABCD":
            assert got[k] == pytest.approx(want[k], rel=1e-6, abs=1e-9)
    rho = el3_tail.rho(c["B3"])
    for k, d in zip(rule.DELTA_KS, rule.delta(fake, c)):
        w = float(el3_pl3.kpt(om, W, [k])[0]) - (c["A3"] + c["B3"] / math.sqrt(k) + c["C3"] * math.log(k) / k + c["D3"] / k)
        assert d == pytest.approx(k * (w - rho * el3_tail.w_hydrogen(k)), abs=1e-8)


# ------------------------------------------------------------------------------------------------
# The stored chains and rows that the rule reads (differences of rows only; no E0(K), no value)
# ------------------------------------------------------------------------------------------------
def test_terms_made_of_stored_chains_are_the_ones_the_rule_s_text_names():
    tails = {fam: max(rule.chain_tail(n, t)["tail"] for n, t in items) for fam, items in rule.TAILS.items()}
    caps = {fam: 2 * abs(rule.cut_at(*full) - rule.cut_at(*capped)) for fam, (full, capped) in rule.CAPS.items()}
    even = {fam: rule.even_scatter(n, texts, first)["term"] for fam, (n, texts, first) in rule.EVEN.items()}
    for fam in rule.TAILS:
        assert tails[fam] == pytest.approx(rule.SEEN_TERMS[f"(d) {fam}"], rel=0.03)
        assert caps[fam] == pytest.approx(rule.SEEN_TERMS[f"(d') {fam}"], rel=0.05)
    for fam in drv.EVEN:
        assert even[fam] == pytest.approx(rule.SEEN_TERMS[f"(e) {fam}"], rel=0.02)
    # 3F^o: the chain with the value's caps is read to 18 and the one with caps of 1 to 19; the power law gives
    # the largest guess on both, and the larger of the two is the term
    a, b = (rule.chain_tail(n, t) for n, t in rule.TAILS["Fo"])
    assert (a["read_to"], b["read_to"]) == (18, 19)
    assert a["tail"] == a["P4"] == pytest.approx(0.01027, rel=0.01) and b["tail"] == b["P4"] == pytest.approx(0.01259, rel=0.01)
    assert a["G4"] == pytest.approx(0.00444, rel=0.01) and 1.7 < b["exponent4"] < a["exponent4"] < 2.0
    # 3P^o: the last four steps fall too slowly for a power law with a finite sum, so the geometric guess stands
    po = rule.chain_tail(*rule.TAILS["Po"][0])
    assert po["P4"] is None and po["tail"] == po["G4"] > po["G6"] > 2 * po["last_step"]
    # together: the part of u that the second pair's functions carry, known before the rule's rows
    assert sum(tails.values()) + sum(caps.values()) + sum(even.values()) == pytest.approx(0.0180, abs=3e-4)


def test_direction_steps_read_before_the_push():
    """Run 23's table (el3_p_explore_run23.py): differences of two partial rows at the state Omega = 6."""
    import el3_p_explore_run23 as r23
    entries = r23.table()
    seen = [e for e in entries if e["term"] == "(b)" and e["row"] not in rule.NEW and e["base"] not in rule.NEW]
    assert len(seen) == len(rule.DIRECTIONS) - 1 == 31 and all(e["stored"] and e["guards"] == [] for e in seen)
    assert sum(e["in_u"] for e in seen) == pytest.approx(rule.SEEN_TERMS["(b) the directions stored at the push"], rel=0.005)
    step = {e["label"]: e["step"] for e in entries if e["stored"]}
    # the bulk sets one step up on top of the value's odd families: the second pair's functions hold what the
    # step 3 -> 4 added to run 18's 3F^o family (+0.0073, NOTES.md 27)
    assert step["Fo: bulk sets 3 -> 4 on the value's family"] == pytest.approx(-0.000050, abs=2e-6)
    assert step["Po: bulk sets 3 -> 4 on the value's family"] == pytest.approx(-0.000198, abs=2e-6)
    assert step["Do: bulk sets 3 -> 4 on the value's family"] == pytest.approx(-0.000040, abs=2e-6)
    assert step["De: half steps of the ladder"] == pytest.approx(0.001445, abs=2e-6)
    assert step["Pe: half steps of the ladder"] == pytest.approx(0.000916, abs=2e-6)
    assert step["Po: half steps of the ladder"] == pytest.approx(-0.000405, abs=2e-6)
    # 3S^e: the two rows that stand in for half steps, and the row that is read and not used
    dense = next(e for e in seen if "three rungs for two" in e["label"])
    moved = next(e for e in seen if "moved by half a step" in e["label"])
    assert dense["step"] == pytest.approx(-0.005107, abs=2e-6) and dense["in_u"] == max(e["in_u"] for e in seen)
    assert moved["step"] == pytest.approx(-0.000022, abs=2e-6)
    unused = [e for e in entries if e["term"] == "not used:"]
    assert len(unused) == 1 and unused[0]["row"] == "S6_Se_r1_half" and unused[0]["guards"] == []
    assert unused[0]["step"] == pytest.approx(0.066812, abs=2e-6) and unused[0]["in_u"] == 0.0
    assert unused[0]["closure_uv"] == pytest.approx([-3.1190, -3.1522], abs=1e-4)          # of -3.84512: 81 and 82 per cent
    rows = rule.load_rows()
    far = drv.fitted_step(rows["S6_Se_pp35_T5"], rows["S6_O3"], "LW", "G9", family="Se")
    near = drv.fitted_step(rows["S6_Se_pp35_T5"], rows["S6_O3_oddbulk4_SePe_r2"], "LW", "G9", family="Se")
    assert far == pytest.approx(24.394, abs=1e-3) and near == pytest.approx(0.3376, abs=1e-4)
    assert all(e["in_u"] < 1e-7 for e in entries if e["term"] == "(c)")                    # the quadrature order


def test_stored_rows_of_the_rule_exist_and_pass_its_row_guards():
    rows = rule.load_rows()
    seen = [n for n in rule.needed_rows() if n not in rule.NEW]
    missing = [n for n in seen if n not in rows]
    assert not missing, missing
    assert {n: rule.row_guards(rows[n]) for n in seen if rule.row_guards(rows[n])} == {}
    # W's rows are the bases the rule names (guard G7), and every direction's two rows hold its family
    assert rule.shape_guard(rows, tuple(p for p in rule.W_PARTS if p[0] in rows), 10) == []
    for label, fam, row, base in rule.DIRECTIONS + rule.ORDER:
        if row not in rows or base not in rows:
            assert row in rule.NEW or base in rule.NEW, label
            continue
        assert fam in rows[row]["families"] and fam in rows[base]["families"], label
        assert rows[row]["omega_s"] == rows[base]["omega_s"] == 6, label


# ------------------------------------------------------------------------------------------------
# The rule's stored output (run 23's addendum: applied once, pushed, then compared by script)
# ------------------------------------------------------------------------------------------------
def test_stored_output_of_the_rule_and_its_comparison():
    out = json.loads((W3 / "el3_23P.json").read_text())
    res = out["rule"]
    assert "why" not in res and res["value"] == res["est_V"] == res["forms"]["LW on G9"]
    assert res["value"] == pytest.approx(-1045.278567, abs=2e-6) and res["u"] == pytest.approx(0.086225, abs=2e-6)
    b = res["budget"]
    assert res["u"] == pytest.approx(sum(b.values()), rel=1e-12) and len(b) == 1 + len(rule.DIRECTIONS) + len(rule.ORDER) + 3 + 3 + 3 + 5
    assert b["(a) the state"] == pytest.approx(2 * abs(res["value"] - res["est_W"]), rel=1e-12) == pytest.approx(0.010712, abs=2e-6)
    assert sum(v for k, v in b.items() if k.startswith("(b) ")) == pytest.approx(0.046867, abs=5e-6)
    assert sum(v for k, v in b.items() if k.startswith("(d) ")) == pytest.approx(0.013677, abs=5e-6)
    assert b["(f) forms and grids"] == pytest.approx(0.005629, abs=2e-6) and b["(g) constants"] == pytest.approx(0.003524, abs=2e-6)
    # the fitted p is small, so the floor at |p| = 10 sets the exactly-known-case term
    p = res["fit_LW_on_G9"]["coefficients E, p, q, s, m"][1]
    assert p == pytest.approx(-0.6134, abs=1e-4) and b["(t) estimator on the exactly known case"] == pytest.approx(1.4712e-3, rel=1e-3)
    # the guards that read the fit and the response, with their margins
    assert max(map(abs, res["fit_LW_on_G9"]["residuals"])) < 1.3e-5 < rule.LIMITS["residual"]
    assert max(map(abs, res["G6_delta_at_300_1000_3000"])) == pytest.approx(0.1500, abs=1e-3) and rule.LIMITS["delta"] == 1.0
    assert res["directions_not_measured"]["rows that failed G1 or G3"] == {}
    assert out["rows_needed"] == rule.needed_rows() and out["limits"] == rule.LIMITS
    # the comparison was made by script after the push: both published rows agree under the section 2 rule
    text = (W3 / "compare_el3_p_output.txt").read_text().splitlines()
    rows = [line for line in text if line.startswith("E_L3 (2^3P)")]
    assert len(rows) == 2 and all(line.split()[-1] == "agree" and "-1045.271" in line for line in rows)


# ------------------------------------------------------------------------------------------------
# Run 24: the reading of the budget against the comparison (el3_p_reading.py; made after the comparison)
# ------------------------------------------------------------------------------------------------
def test_reading_of_the_budget_is_arithmetic_on_the_stored_output():
    import el3_p_reading as rd
    out = json.loads((W3 / "el3_23P.json").read_text())
    stored = json.loads((W3 / "el3_p_reading.json").read_text())
    r = rd.reading(out, -1045.271, 0.008)
    assert json.loads(json.dumps(r)) == stored["reading"]            # the stored reading is this function's output
    res = out["rule"]
    # 1. the comparison's interval for our error, and how much wider our u is
    assert r["difference"] == pytest.approx(-0.007567, abs=2e-6)
    assert r["error_interval_if_reference_is_right"] == pytest.approx([-0.015567, 0.000433], abs=2e-6)
    assert r["u_over_largest_allowed_error"] == pytest.approx(0.086225 / 0.015567, rel=1e-3)
    # 2. the kinds add up to the rule's u; every budget line belongs to one kind; the root of the sum of squares
    assert sum(r["by_kind"].values()) == pytest.approx(res["u"], rel=1e-12) and set(map(rd.kind_of, res["budget"])) == set(rd.KINDS)
    assert r["root_sum_of_squares"] == pytest.approx(math.sqrt(sum(v * v for v in res["budget"].values())), rel=1e-12)
    assert 0.0225 < r["root_sum_of_squares"] < 0.0227 and r["single_terms"] == len(res["budget"]) == 49
    # 3. the signed steps: recomputed here from the row names of the rule, family by family
    total = 0.0
    for fam in rd.FAMILIES:
        steps = [v for k, v in res["steps_signed"].items() if k.startswith(fam + ": ") and "quadrature" not in k]
        f = r["directions_by_family"][fam]
        assert f["rows"] == len(steps) and f["signed"] == pytest.approx(sum(steps), abs=1e-15)
        assert f["twice_abs"] == pytest.approx(2 * sum(map(abs, steps)), rel=1e-12)
        total += sum(steps)
    assert sum(f["rows"] for f in r["directions_by_family"].values()) == len(rule.DIRECTIONS) == 32
    s = r["signed"]
    assert s["directions"] == pytest.approx(total, abs=1e-15) and s["directions"] == pytest.approx(0.004687, abs=2e-6)
    assert s["tails_one_sided_up_to"] == pytest.approx(0.013677, abs=2e-6) and s["outside_the_caps"] == pytest.approx(0.000328, abs=2e-6)
    lo, hi = s["single_steps_point_to"]
    a_lo, a_hi = r["allowed_for_true_minus_ours"]
    assert lo == pytest.approx(0.005015, abs=3e-6) and hi == pytest.approx(0.018692, abs=3e-6)
    assert a_lo < lo < a_hi < hi                                     # the two intervals overlap; neither holds the other
    # 4. the line through G6's three points
    g = r["G6_line"]
    assert g["a"] == pytest.approx(-0.0098, abs=2e-4) and g["b"] == pytest.approx(5.295e-5, rel=2e-3)
    assert g["b_over_u_A3"] == pytest.approx(0.365, abs=0.005) and g["largest_residual"] < 0.004
    # the text names the reading as made after the comparison and as no value
    text = (W3 / "el3_p_reading.txt").read_text()
    assert "AFTER the comparison" in text and "No value of E_L3 is formed" in text


def test_line_through_gives_back_a_known_line():
    import el3_p_reading as rd
    a, b, resid = rd.line_through((300.0, 1000.0, 3000.0), [0.25 + 2e-4 * k for k in (300.0, 1000.0, 3000.0)])
    assert a == pytest.approx(0.25, abs=1e-12) and b == pytest.approx(2e-4, rel=1e-10) and resid < 1e-12


@pytest.mark.slow
def test_weights_of_the_constants_in_the_value():
    """Recomputed from the value's three rows (20 s): the weights of B_3, C_3, D_3 against the estimator's own
    bracket, and A_3's weight zero (the linear term)."""
    import el3_p_reading as rd
    out = json.loads((W3 / "el3_23P.json").read_text())
    w = rd.weights(out)
    stored = json.loads((W3 / "el3_p_reading.json").read_text())["weights"]
    for name in "ABCD":
        for k in ("per_unit", "moved_by_C5", "moved_by_C5_six"):
            assert w[name][k] == pytest.approx(stored[name][k], abs=1e-7), (name, k)
    assert abs(w["A"]["per_unit"]) < 1e-6
    assert w["B"]["per_unit"] == pytest.approx(-25.69, abs=0.01) and w["C"]["per_unit"] == pytest.approx(-8.913, abs=0.002)
    assert w["D"]["per_unit"] == pytest.approx(-2.0218, abs=0.0005)
    # the estimator is linear in the constants: C5's deviation times the weight
    c5 = out["rule"]["check_C5_joint_reported"]
    for name in "BCD":
        assert w[name]["moved_by_C5"] == pytest.approx(w[name]["per_unit"] * c5[name]["fit_minus_exact"], rel=1e-5)
