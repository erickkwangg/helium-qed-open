"""W3 run 17: the response driver of E_L3 of 2^3P (helium/w3/el3_p_pl3.py).

The tests read stored rows and made-up rows; none forms an E0(K), a fit of a row or a value of E_L3, and none
compares anything with a published number. Two tests build small rows and are marked slow.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el3_p_pl3 as drv  # noqa: E402

ROWS = ROOT / "helium/w3/el3_p_pl3_rows"
SYM_ROWS = ROOT / "helium/w3/el3_p_sym_rows"


def made_up_row():
    rng = np.random.default_rng(7)
    fam = {}
    for name, n in (("Po", 5), ("Do", 4), ("Fo", 6)):
        om = np.sort(rng.uniform(0.05, 50.0, n))
        if name == "Po":
            om[0] = 3e-3          # the reference pseudostate (nearer zero in a real row)
        sg = rng.normal(size=n)
        ta = sg / om
        part = {"omegas": om.tolist(), "sigma": sg.tolist(), "tau": ta.tolist(),
                "closure": {"tt": float(ta @ ta), "tS": float(ta @ sg), "SS": float(sg @ sg)}}
        if name == "Po":
            part["reference"] = {"index": 0, "omega": 3e-3, "overlap": 0.999999, "weight_SS": float(sg[0]**2),
                                 "W": float(-0.3 * sg[0]**2)}
        fam[name] = part
    for name, n in (("Se", 4), ("Pe", 3), ("De", 5)):
        om = np.sort(rng.uniform(0.05, 50.0, n))
        if name == "Se":
            om[0] = -0.042
        aw, bd = rng.normal(size=n), rng.normal(size=n)
        au, av = om * aw, om * bd
        fam[name] = {"omegas": om.tolist(), "alpha_u": au.tolist(), "alpha_v": av.tolist(), "alpha_w": aw.tolist(),
                     "beta_d": bd.tolist(),
                     "closure": {"wd": float(aw @ bd), "wv": float(aw @ av), "uv": float(au @ av), "ud": float(au @ bd)}}
    return {"families": fam, "L2": 2.0, "omega_s": 4}


def test_weights_and_kpt_of_a_made_up_row():
    row = made_up_row()
    om, W = drv.weights(row)
    assert om.size == W.size == 27
    # by hand: -(3/10) sigma^2 for the odd families, +(2/10) alpha_u alpha_v for the even ones
    by_hand = 0.0
    k = 7.0
    for name, part in row["families"].items():
        o = np.array(part["omegas"])
        if name in drv.ODD:
            by_hand += k * np.sum(-0.3 * np.array(part["sigma"])**2 / (o + k))
        else:
            by_hand += k * np.sum(0.2 * np.array(part["alpha_u"]) * np.array(part["alpha_v"]) / (o + k))
    assert abs(drv.kpt(row, [k])[0] - by_hand) < 1e-13 * abs(by_hand)
    # the closure of A_3 is the sum of the weights, and the limit of kPt
    assert abs(drv.closures(row)["A3"] - W.sum()) < 1e-12 * abs(W).sum()
    assert abs(drv.kpt(row, [1e12])[0] - W.sum()) < 1e-9 * abs(W).sum()
    # drop_reference removes exactly the term of the reference pseudostate
    ref = row["families"]["Po"]["reference"]
    diff = drv.kpt(row, [k])[0] - drv.kpt(row, [k], drop_reference=True)[0]
    assert abs(diff - k * ref["W"] / (ref["omega"] + k)) < 1e-13


def test_direct_form_equals_kpt_when_the_identity_holds():
    # the made-up row has sigma = omega tau, alpha_u = omega alpha_w, alpha_v = omega beta_d state by state,
    # so (k^3/10)[3 <t|G|t> - 2 <w|G|d>] minus its k^2 and k terms is kPt (the operator identity of the docstring)
    row = made_up_row()
    ks = np.array([0.3, 1.0, 4.0])
    a, b = drv.direct_kpt(row, ks), drv.kpt(row, ks)
    assert np.max(np.abs(a - b)) < 1e-9 * np.max(np.abs(b))
    # and a wrong factor is seen
    row["families"]["Fo"]["tau"] = (1.01 * np.array(row["families"]["Fo"]["tau"])).tolist()
    assert np.max(np.abs(drv.direct_kpt(row, ks) - b)) > 1e-5 * np.max(np.abs(b))


def test_principal_value_of_the_low_integral():
    mp = pytest.importorskip("mpmath")
    mp.mp.dps = 30
    for om in (-0.042, 3e-6, 0.7, 40.0):
        for K in (0.5, 30.0, 2000.0):
            if om < 0:      # principal value: split symmetrically around the pole
                pole = -om
                eps = mp.mpf(10) ** -12
                f = lambda k: k / (om + k)                                   # noqa: E731
                exact = mp.quad(f, [0, pole / 2, pole - eps]) + mp.quad(f, [pole + eps, 2 * pole, K / 2 + pole, K])
            else:
                exact = mp.quad(lambda k: k / (om + k), mp.linspace(0, K, 12))
            got = float(drv.pv_kernel(np.array([om]), K)[0])
            assert abs(got - float(exact)) < 5e-9 * max(K, 1.0), (om, K)
    assert float(drv.pv_kernel(np.array([0.0]), 10.0)[0]) == 10.0
    # the derivative of the closed form is kPt (away from the pole)
    row = made_up_row()
    for K in (0.5, 30.0, 700.0):
        h = 1e-4 * K
        num = (drv.low_integral(row, K + h) - drv.low_integral(row, K - h)) / (2 * h)
        assert abs(num - drv.kpt(row, [K])[0]) < 1e-6 * abs(drv.kpt(row, [K])[0])


def test_steps_are_linear_and_vanish_for_equal_rows():
    base, row, third = made_up_row(), made_up_row(), made_up_row()
    assert all(v == 0 for v in drv.step(base, row)["kPt"])
    assert drv.fitted_step(row, base) == 0
    row["families"]["Fo"]["sigma"] = (1.001 * np.array(row["families"]["Fo"]["sigma"])).tolist()
    third["families"]["De"]["alpha_u"] = (1.002 * np.array(third["families"]["De"]["alpha_u"])).tolist()
    for form, grid in drv.FITS:
        a = drv.fitted_step(row, base, form, grid)
        b = drv.fitted_step(third, row, form, grid)
        c = drv.fitted_step(third, base, form, grid)
        assert abs(a + b - c) < 1e-9 * (abs(a) + abs(b) + 1e-30)


def test_family_steps_see_only_the_families_that_changed_and_add_up():
    base, row = made_up_row(), made_up_row()
    for r in (base, row):
        r.update(points=1000, order=8)
        for name, part in r["families"].items():
            part["N"] = len(part["omegas"])
            key = "SS" if name in drv.ODD else "uv"
            part["direct"] = {key: 1.1 * part["closure"][key]}
    # enlarge two families of `row`: one more pseudostate each
    fo, se = row["families"]["Fo"], row["families"]["Se"]
    fo["omegas"].append(400.0), fo["sigma"].append(0.7), fo["tau"].append(0.7 / 400.0)
    se["omegas"].append(900.0), se["alpha_u"].append(0.4), se["alpha_v"].append(-0.9)
    se["alpha_w"].append(0.4 / 900.0), se["beta_d"].append(-0.001)
    fo["N"] += 1
    se["N"] += 1
    steps = drv.family_steps(row, base)
    assert sorted(steps) == ["Fo", "Se"]
    # one pseudostate more: its own term, by hand
    K = 1000
    assert abs(steps["Fo"]["E0"][K] - drv.PREF * (-0.3 * 0.49) * (K - 400.0 * math.log1p(K / 400.0))) < 1e-12
    assert abs(steps["Se"]["E0"][K] - drv.PREF * (0.2 * 0.4 * -0.9) * (K - 900.0 * math.log1p(K / 900.0))) < 1e-12
    # the families' steps add up to the step of the whole row, for the integral and for every fit
    whole = drv.step(row, base, Ks=(300, 1000, 3000))
    for K in (300, 1000, 3000):
        assert abs(steps["Fo"]["E0"][K] + steps["Se"]["E0"][K] - whole["E0"][K]) < 1e-10 * abs(whole["E0"][K])
    for form, grid in (("LW", "G9"), ("L", "M")):
        parts = steps["Fo"]["fitted"][f"{form} on {grid}"] + steps["Se"]["fitted"][f"{form} on {grid}"]
        assert abs(parts - drv.fitted_step(row, base, form, grid)) < 1e-9 * abs(parts)
    # rows of different rules or of different states are refused unless asked for
    row["points"] = 999
    with pytest.raises(ValueError):
        drv.family_steps(row, base)
    assert sorted(drv.family_steps(row, base, other_rule=True)) == ["Fo", "Se"]
    row["omega_s"] = 8
    with pytest.raises(ValueError):
        drv.family_steps(row, base, other_rule=True)
    # run 18: the state's step, family by family, also from a partial row (only the families both rows hold)
    both = drv.family_steps(row, base, other_rule=True, other_state=True)
    assert sorted(both) == ["Fo", "Se"] and both["Fo"]["E0"] == steps["Fo"]["E0"]
    part = dict(row, families={"Se": row["families"]["Se"]})
    assert list(drv.family_steps(part, base, other_rule=True, other_state=True)) == ["Se"]
    assert list(drv.family_steps(row, dict(base, families={"Fo": base["families"]["Fo"]}), other_rule=True,
                                 other_state=True)) == ["Fo"]


def test_merge_takes_one_family_from_another_row():
    base = json.loads((ROWS / "S6_O3.json").read_text())
    other = json.loads((ROWS / "S6_O3_oddbulk4_SePe_r2.json").read_text())
    row = drv.merge(base, other, ("Se",))
    assert row["families"]["Se"] == other["families"]["Se"]
    assert all(row["families"][k] == base["families"][k] for k in ("Po", "Do", "Fo", "Pe", "De"))
    steps = drv.family_steps(row, base)
    assert list(steps) == ["Se"]
    assert steps["Se"] == drv.family_steps(other, base)["Se"]
    ks = np.array([1.0, 100.0, 3000.0])
    assert np.allclose(drv.kpt(row, ks) - drv.kpt(base, ks),
                       drv.kpt(other, ks) * 0 + ks * (np.sum(drv.weights(other, family="Se")[1] / (drv.weights(other, family="Se")[0] + ks[:, None]), axis=1)
                                                    - np.sum(drv.weights(base, family="Se")[1] / (drv.weights(base, family="Se")[0] + ks[:, None]), axis=1)),
                       rtol=1e-9, atol=1e-12)
    assert abs(row["trk"] - (base["trk"] - base["families"]["Se"]["trk"] + other["families"]["Se"]["trk"])) < 1e-14
    assert abs(row["closure"]["A3"] - drv.weights(row)[1].sum()) < 1e-10
    plain = json.loads((ROWS / "S4_O3_r160_plain.json").read_text())
    with pytest.raises(ValueError):
        drv.merge(base, plain, ("Se",))
    # partial rows (build --families ...) put together give the full row again
    def partial(row, fams):
        out = {k: v for k, v in row.items() if k not in ("families", "trk", "closure", "kgrid", "kPt")}
        out["families"] = {k: row["families"][k] for k in fams}
        return out
    whole = drv.merge(drv.merge(partial(base, ("Po", "Do")), partial(base, ("Fo", "Se")), ("Fo", "Se")),
                      partial(base, ("Pe", "De")), ("Pe", "De"))
    assert list(whole["families"]) == list(base["families"]) and whole["families"] == base["families"]
    assert whole["kPt"] == base["kPt"] and whole["closure"] == base["closure"] and whole["trk"] == base["trk"]
    assert "kPt" not in drv.merge(partial(base, ("Po",)), partial(base, ("Se",)), ("Se",))


def test_families_are_el3_p_sym_families_and_one_option_moves_one_family():
    import el3_p_sym as sym
    rungs = ("5", "10", "20", "40", "80", "160")
    fam = drv.families(3, rungs)
    # the six-family row of run 16 (el3_p_sym_rows/S4_O3_n8_rungs_d1.json) has these sizes
    stored = json.loads((SYM_ROWS / "S4_O3_n8_rungs_d1.json").read_text())
    assert {k: len(v) for k, v in fam.items()} == {k: v["N"] for k, v in stored["families"].items()}
    for name, basis in fam.items():
        assert basis == sym.family_basis(name, 3, rungs=rungs, rung_omega=1, po_d_omega=1 if name == "Po" else None)
    one = drv.families(3, rungs, rung_omega_family={"Se": 2})
    assert [k for k in fam if len(one[k]) != len(fam[k])] == ["Se"]
    two = drv.families(3, rungs, omega_family={"Fo": 4})
    assert [k for k in fam if len(two[k]) != len(fam[k])] == ["Fo"]
    none = drv.families(3, rungs, po_d_omega=-1)
    assert all(kind == "1" for kind, _ in none["Po"]) and any(kind == "q1" for kind, _ in fam["Po"])
    more = drv.families(3, rungs, spectators=("3/5", "2", "5/2"))
    assert all(len(more[k]) > len(fam[k]) for k in fam)


def test_d_wave_vector_depends_on_plain_functions_two_powers_higher_exactly():
    """Found in run 17 by a singular matrix: r1.r2 = (r1^2 + r2^2 - r12^2)/2, so the vector q1 times a primitive
    of total power n is a combination of plain 3P^o functions of total power n + 2. Exact (rational overlap
    matrices): with plain rungs to rung Omega = 2 the basis with q1 of power 0 is singular, and the driver's
    family, which leaves those functions out, is not."""
    import el3_p_sym as sym
    raw = sym.family_basis("Po", 0, rungs=("5",), rung_omega=2, spectators=("2",), po_d_omega=1)
    kept = drv.families(0, ["5"], rung_omega=2, po_d_omega=1, spectators=("2",), which=("Po",))["Po"]
    dropped = [x for x in raw if x not in kept]
    assert len(dropped) == 1 and dropped[0][0] == "q1" and dropped[0][1].a + dropped[0][1].b + dropped[0][1].c == 0
    assert sym.exact_overlap("Po", raw).det() == 0
    assert sym.exact_overlap("Po", kept).det() != 0
    # with rungs to rung Omega = 1 nothing is dropped (run 16's family)
    assert drv.families(0, ["5"], rung_omega=1, po_d_omega=1, which=("Po",))["Po"] == sym.family_basis(
        "Po", 0, rungs=("5",), rung_omega=1, po_d_omega=1)


RUNGS11 = ("5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120")


def test_rung_selection_with_plain_rules_is_the_family_of_the_older_options():
    """Run 18: a selection by rules. One rule 'any:any:T' is the set with a + b + c <= T on every rung, in the
    same order; for 3P^o the general test for a dependent q1 function drops what run 17's rule dropped."""
    base = drv.families(3, RUNGS11)
    assert {k: len(v) for k, v in base.items()} == {"Po": 324, "Do": 236, "Fo": 472, "Se": 115, "Pe": 121, "De": 351}
    assert drv.families(3, RUNGS11, rung_spec={f: ["any:any:1"] for f in base}) == base
    two = drv.families(3, RUNGS11, rung_omega_family={"Po": 2, "Do": 2, "Se": 2, "De": 2}, po_d_omega=1)
    spec = drv.families(3, RUNGS11, rung_spec={"Po": ["1k:any:2", "1s:any:2", "q1k:any:1"], "Do": ["any:any:2"],
                                               "Se": ["any:any:2"], "De": ["11k:any:2", "11s:any:2", "12k:any:2"]})
    assert spec == two and len(two["Po"]) == 566
    # a family that is not built takes no notice of its rule
    assert drv.families(3, RUNGS11, rung_spec={"Do": ["any:any:2"]}, which=("Se",)) == {"Se": base["Se"]}


def test_rung_selection_keeps_one_channel_one_spectator_and_caps_two_powers():
    from integrals import to_fmpq
    base = drv.families(3, RUNGS11, which=("Do", "Fo", "Se"))
    sel = drv.families(3, RUNGS11, which=("Do", "Fo", "Se"),
                       rung_spec={"Do": ["any:any:1", "n1k:3/5:4:1:1"], "Fo": ["any:any:1", "112k:3/5:3:1:1"],
                                  "Se": ["any:any:2", "dk:3/5:4:any:2"]})
    full = drv.families(3, RUNGS11, rung_omega=4, which=("Do", "Fo", "Se"))
    # a + b + c <= 4 with a <= 1 and c <= 1: 16 functions, 4 of them in the base; <= 3: 12
    assert len(sel["Do"]) == 236 + 11 * 12 and len(sel["Fo"]) == 472 + 11 * 8
    for fam, kind in (("Do", "n1"), ("Fo", "112")):
        added = [x for x in sel[fam] if x not in base[fam]]
        assert len(added) == len(sel[fam]) - len(base[fam]) and all(x in full[fam] for x in sel[fam])
        for k, f in added:
            assert k == kind and f.beta == to_fmpq("3/5") and f.alpha >= 5 and f.a <= 1 and f.c <= 1
            assert 2 <= f.a + f.b + f.c <= (4 if fam == "Do" else 3)
    # 3S^e: the cap on r12 alone; the spectator 2 keeps a + b + c <= 2
    added = [f for _, f in sel["Se"] if f.alpha >= 5 and f.a + f.b + f.c > 2]
    assert added and all(f.beta == to_fmpq("3/5") and f.c <= 2 for f in added)
    assert len(sel["Se"]) == 27 + 11 * 10 + 11 * (35 - 4)          # 35 with a + b + c <= 4; c = 3 (3) and c = 4 (1) left out
    with pytest.raises(ValueError):
        drv.parse_rung_rule("n1k:3/5")
    assert drv.parse_rung_rule("n1k:3/5:4:1") == ("n1k", "3/5", 4, 1, None)
    assert drv.parse_rung_rule("any:any:2:any:1") == ("any", "any", 2, None, 1)


def test_rung_selection_drops_a_q1_function_only_if_its_four_plain_functions_are_there():
    """Exact (rational overlap matrices). q1 of power 0 on the pair (5, 2) is a combination of the plain functions
    (2,0,0), (0,2,0), (0,0,2) on (5, 2) and (0,2,0) on (2, 5). With all four the selection leaves q1 out; with
    the last one missing q1 is kept, and the overlap matrix is not singular."""
    import el3_p_sym as sym
    with_all = drv.rung_selection("Po", ["5"], ("2",), ["1k:any:2", "1s:any:2", "q1k:any:0"])
    assert all(kind == "1" for kind, _ in with_all) and len(with_all) == 20
    without = drv.rung_selection("Po", ["5"], ("2",), ["1k:any:2", "q1k:any:0"])
    assert [kind for kind, _ in without].count("q1") == 1 and len(without) == 11
    assert sym.exact_overlap("Po", without).det() != 0
    q1 = [x for x in without if x[0] == "q1"]
    assert sym.exact_overlap("Po", with_all + q1).det() == 0


def test_bulk_selection_adds_each_function_once_and_gives_a_raised_bulk_set_again():
    """Run 19: --bulk-spec. Both bulk pairs with the rule any:any:4 give the family with bulk sets at Omega = 4,
    function for function, after the older functions and in either order of an unequal pair; a diffuse pair is
    all new; a rule with a channel adds that channel only; only the named family changes."""
    import el3_p_sym as sym
    from integrals import to_fmpq
    spec = {"Fo": ["any:any:1", "112k:3/5:4:1:1"]}
    base = drv.families(3, RUNGS11, which=("Fo", "Se"), rung_spec=spec)
    raised = drv.families(4, RUNGS11, which=("Fo", "Se"), rung_spec=spec)
    for first in (("3/5", "2"), ("2", "3/5")):
        both = drv.families(3, RUNGS11, which=("Fo", "Se"), rung_spec=spec,
                            bulk_spec={"Fo": [first + ("any:any:4",), ("5/2", "5/2", "any:any:4")],
                                       "Do": [("1/4", "2", "any:any:3")]})
        assert both["Se"] == base["Se"] and set(both) == {"Fo", "Se"}
        assert both["Fo"][:len(base["Fo"])] == base["Fo"] and len(set(both["Fo"])) == len(both["Fo"]) == 694
        assert set(both["Fo"]) == set(raised["Fo"])
    diffuse = drv.families(3, RUNGS11, which=("Fo",), rung_spec=spec, bulk_spec={"Fo": [("1/4", "2", "any:any:3")]})["Fo"]
    new = diffuse[len(base["Fo"]):]
    assert sorted(new, key=repr) == sorted(sym.family_basis("Fo", 3, pairs=(("1/4", "2"),)), key=repr) and len(new) == 80
    # one channel: the d wave on the exponent 2 with the p wave on 3/5, powers 4 and 5 (the bulk sets hold 0 to 3)
    one = drv.families(3, RUNGS11, which=("Fo",), rung_spec=spec, bulk_spec={"Fo": [("2", "3/5", "112k:any:5")]})["Fo"]
    added = one[len(base["Fo"]):]
    assert len(added) == 15 + 21 and one[:len(base["Fo"])] == base["Fo"]
    assert all(kind == "112" and f.alpha == 2 and f.beta == to_fmpq("3/5") and f.a + f.b + f.c in (4, 5) for kind, f in added)
    # two items for one family are applied one after the other
    two = drv.families(3, RUNGS11, which=("Fo",), rung_spec=spec,
                       bulk_spec={"Fo": [("2", "3/5", "112k:any:5"), ("2", "3/5", "112k:any:4", "111s:any:4")]})["Fo"]
    assert len(two) == len(one) + 15 and len(set(two)) == len(two)


def test_bulk_selection_refuses_what_would_make_a_family_dependent():
    """An even family holds the same functions for either order of an unequal pair, as different primitives:
    the other order of a bulk pair is refused. A q1 function of 3P^o is left out if the family holds the four
    plain functions it is a combination of (exact: the overlap matrix with it is singular)."""
    import el3_p_sym as sym
    for fam in ("Se", "Pe", "De"):
        with pytest.raises(ValueError):
            drv.families(3, RUNGS11, which=(fam,), bulk_spec={fam: [("2", "3/5", "any:any:4")]})
        got = drv.families(3, RUNGS11, which=(fam,), bulk_spec={fam: [("3/5", "2", "any:any:4")]})[fam]
        base = drv.families(3, RUNGS11, which=(fam,))[fam]
        assert len(set(got)) == len(got) == len(base) + len(sym.family_basis(fam, 4, pairs=(("3/5", "2"),))) - len(
            sym.family_basis(fam, 3, pairs=(("3/5", "2"),)))
    base = drv.families(2, [], which=("Po",))["Po"]
    assert all(kind == "1" for kind, _ in base)
    # q1 of power 0 on (3/5, 2): its four plain functions have power 2 and are in the bulk sets at Omega = 2
    assert drv.families(2, [], which=("Po",), bulk_spec={"Po": [("3/5", "2", "q1k:any:0")]})["Po"] == base
    q1 = drv.rung_selection("Po", ["3/5"], ("2",), ["q1k:any:0"])
    assert len(q1) == 1 and sym.exact_overlap("Po", base + q1).det() == 0
    # with the bulk sets at Omega = 1 they are not there: q1 is kept, and the family is not singular
    kept = drv.families(1, [], which=("Po",), bulk_spec={"Po": [("3/5", "2", "q1k:any:0")]})["Po"]
    assert kept[-1] == q1[0] and len(kept) == len(drv.families(1, [], which=("Po",))["Po"]) + 1
    assert sym.exact_overlap("Po", kept).det() != 0


def test_k_half_of_one_added_pole_is_its_omega():
    """Run 19's reading (el3_p_explore_run19.py): a pole of weight dW at omega_0 changes its family's part of
    kPt by dW k/(omega_0 + k), half of the limit at k = omega_0; the limit is the change of the closure."""
    import el3_p_explore_run19 as ex
    base = made_up_row()
    row = json.loads(json.dumps(base))
    part = row["families"]["Fo"]
    part["omegas"].append(46.5)
    part["sigma"].append(0.02)
    part["tau"].append(0.02 / 46.5)
    part["closure"]["SS"] += 0.02**2
    assert abs(ex.k_half(row, base, "Fo", top=1e9) / 46.5 - 1) < 1e-6
    d = ex.family_kpt(row, "Fo", [1e5, 1e12]) - ex.family_kpt(base, "Fo", [1e5, 1e12])
    assert abs(d[0] / (-0.3 * 0.02**2 * 1e5 / (46.5 + 1e5)) - 1) < 1e-9
    assert abs(d[1] / (ex.closure_a3_part(part, "Fo") - ex.closure_a3_part(base["families"]["Fo"], "Fo")) - 1) < 1e-9
    assert ex.k_half(base, base, "Fo") is None
    # the other families' parts are untouched
    assert np.all(ex.family_kpt(row, "Do", [3.0, 100.0]) == ex.family_kpt(base, "Do", [3.0, 100.0]))


def test_stored_bulk_steps_of_run_19_add_weight_and_never_take_it_away():
    """Differences of stored partial rows (no E0, no fit, no value). Each row of an odd family holds every
    function of its base, so the squared norm of the source's projection cannot fall: the family's part of the
    closure of A_3 does not rise, and the change of kPt at k = 1e5 is that change up to the weight that the
    added functions move above k = 1e5 (a tenth of the change in one row)."""
    import el3_p_explore_run19 as ex
    steps = ex.bulk_steps()
    names = {s["row"] for s in steps}
    assert {"S6_Fo_bulk4_dp35_T4", "S6_Fo_bulk5_dp35_T4", "S6_Po_bulk5_dp35_T4", "S6_Pe_bulk5_pp35_T4"} <= names
    for s in steps:
        assert s["N"][1] > s["N"][0] and s["check3"] < 1e-7
        if s["family"] in drv.ODD:
            assert s["dclosure"] <= 1e-9
            assert abs(s["dkPt"][-1] - s["dclosure"]) < 0.2 * abs(s["dclosure"]) + 1e-6
            assert s["lowest_omega"][1] <= s["lowest_omega"][0] + 1e-6      # Hylleraas-Undheim-MacDonald
    by = {s["row"]: s for s in steps}
    # run 18's reading of the 3F^o step, and the next step of the same direction
    assert abs(by["S6_Fo_bulk4_dp35_T4"]["dkPt"][-1] + 1.35e-4) < 2e-6
    assert by["S6_Fo_bulk5_dp35_T4"]["dkPt"][-1] < by["S6_Fo_bulk4_dp35_T4"]["dkPt"][-1] < 0
    # the second pair of 3F^o: each row holds the one before, so the weight grows with the power
    chain = [by[n]["dclosure"] for n in ("S6_Fo_dp35_T4_b55_4", "S6_Fo_dp35_T4_b55_6", "S6_Fo_dp35_T4_b55_8") if n in by]
    assert len(chain) >= 2 and all(b < a < 0 for a, b in zip(chain, chain[1:]))
    if "S10_Fo_dp35_T4_b55_8" in by:
        assert by["S10_Fo_dp35_T4_b55_8"]["dclosure"] < by["S10_Fo_dp35_T4_b55_6"]["dclosure"] < 0
    # the same family at the states Omega = 6 and 10: the same step
    assert abs(by["S10_Fo_dp35_T4_b55_6"]["dkPt"][-1] / by["S6_Fo_dp35_T4_b55_6"]["dkPt"][-1] - 1) < 5e-3


def test_add_sums_everything_but_the_split_error():
    a = {"norm": 1.0, "split_error": 3e-16, "direct": {"tt": {"Po": 1.0}}, "vectors": {"t": {"Po": np.array([1.0, 2.0])}}}
    b = {"norm": 2.0, "split_error": 1e-16, "direct": {"tt": {"Po": 0.5}}, "vectors": {"t": {"Po": np.array([0.5, 0.5])}}}
    c = drv._add(a, b)
    assert c["norm"] == 3.0 and c["split_error"] == 3e-16 and c["direct"]["tt"]["Po"] == 1.5
    assert c["vectors"]["t"]["Po"].tolist() == [1.5, 2.5]


def test_constants_are_our_rule_values():
    c, cu = drv.constants()
    a3 = json.loads((ROOT / "helium/w3/el3_a3_23P.json").read_text())["rule"]
    assert c["A3"] == a3["value"] and cu["A3"] == a3["u"]
    assert set(c) == set(cu) == {"A3", "B3", "C3", "D3", "G3", "F3"}
    assert c["B3"] > 0 > c["C3"] and c["D3"] > 1000 and abs(c["G3"]) < 0.1 and abs(c["F3"] - 2.08) < 0.01


def test_remainder_is_kpt_minus_the_large_k_form():
    row = made_up_row()
    c = {"A3": -47.0, "B3": 358.0, "C3": -506.0, "D3": 1121.0}
    ks = np.array([100.0, 1000.0])
    by_hand = drv.kpt(row, ks) - (c["A3"] + c["B3"] / np.sqrt(ks) + c["C3"] * np.log(ks) / ks + c["D3"] / ks)
    assert np.allclose(drv.remainder(row, ks, c), by_hand, rtol=1e-14)
    # a response that is exactly the large-k form has no remainder
    assert np.allclose(drv.asymptote(c, [1e30]), c["A3"])


def stored_rows():
    return sorted(ROWS.glob("*.json"))


@pytest.mark.parametrize("path", stored_rows(), ids=lambda p: p.stem)
def test_stored_rows_pass_their_built_in_checks(path):
    row = json.loads(path.read_text())
    ch = drv.checks(row)
    assert row["driver"] == "el3_p_pl3.py" and "no value" in row["label"]
    assert ch["norm"] < 1e-7 and ch["L2"] < 1e-10 and ch["split"] < 1e-12
    if set(row["families"]) != set(drv.ODD + drv.EVEN):
        # a partial row (build --families ...): only its own families' checks; no closures, no kPt
        assert "kPt" not in row and "closure" not in row
        assert ch["check3"] is not None and ch["check3"] < 1e-7 and ch["orthonormality"] < 1e-100
        if ch["check1"] is not None:
            assert ch["check1"] < 1e-7 and ch["check2"] < 1e-6
        for name, n in ch["negative_omegas"].items():
            if name == "Po" and n == 1:
                # run 19: a 3P^o family that describes the state better than the state's own basis puts the
                # reference pseudostate a little below it (S6_Po_bulk5_dp35_T4: omega = -4.6e-9, state Omega = 6)
                ref = row["families"]["Po"]["reference"]
                assert -1e-7 < ref["omega"] < 0 and ref["omega"] == row["families"]["Po"]["lowest_omega"]
                assert ref["overlap"] > 0.999999 and abs(ref["W"]) < 1e-9 and row["omega_s"] == 6
                continue
            assert n == (1 if name == "Se" else 0)
        return
    # the plain rule (kept only for the row that repeats run 16's) is less exact on the steep functions
    assert ch["check1"] < (1e-6 if row["plain_rule"] else 1e-7) and ch["check2"] < (3e-6 if row["plain_rule"] else 1e-6)
    assert ch["check3"] is not None and ch["check3"] < 1e-7
    assert ch["orthonormality"] < 1e-100
    # 2^3S below 2^3P: one negative omega, in the 3S^e family, and none elsewhere
    assert ch["negative_omegas"] == {"Po": 0, "Do": 0, "Fo": 0, "Se": 1, "Pe": 0, "De": 0}
    assert -0.0425 < row["families"]["Se"]["lowest_omega"] < -0.0415
    # the reference state inside the 3P^o family: found, and without weight
    ref = row["families"]["Po"]["reference"]
    assert ref["overlap"] > 0.99999 and abs(ref["omega"]) < 1e-4 and abs(ref["closure_psi"] - 1) < 1e-4
    assert ref["weight_SS"] < 1e-7 and abs(drv.PREF * ref["W"] * 3000) < 1e-4
    # the stored kPt is the reading function's
    assert np.allclose(drv.kpt(row, row["kgrid"]), row["kPt"], rtol=1e-12, atol=0)
    # every family's closure of <t|t> and <S|S> lies below its own part (a norm) and holds most of it
    for name in drv.ODD:
        part = row["families"][name]
        for key in ("tt", "SS"):
            assert part["closure"][key] <= part["direct"][key] * (1 + 1e-9)
        assert part["closure"]["tt"] > 0.99 * part["direct"]["tt"]
    # the closures tend to the moments of the same state (G_3 is a small difference of large numbers)
    assert abs(row["closure"]["G3"] - row["moments"]["G3"]) < 5e-3
    assert abs(row["closure"]["F3"] / row["moments"]["F3"] - 1) < 0.05
    assert 0.8 < row["closure"]["A3"] / row["moments"]["A3"] <= 1.0 + 1e-9
    assert abs(row["trk"] - 2) < 0.01
    # kPt rises in magnitude toward its closure and never passes it
    k = np.array(row["kPt"])
    assert np.all(np.diff(k) < 0) and abs(k[-1]) < abs(row["closure"]["A3"])


def test_plain_row_gives_run_16s_closure_row_again():
    """The row S4_O3_r160_plain has the basis, the state and the points of el3_p_sym.py's stored six-family row
    (run 16). There the closures are a G^-1 b by 512-bit solves; here they are sums over the pseudostates of a
    double-precision diagonalization. The moments (direct integrals) must agree to rounding."""
    path = ROWS / "S4_O3_r160_plain.json"
    if not path.exists():
        pytest.skip("row not stored")
    row = json.loads(path.read_text())
    old = json.loads((SYM_ROWS / "S4_O3_n8_rungs_d1.json").read_text())
    assert row["points"] == old["points"] and row["plain_rule"]
    for key in ("tt", "tS", "SS", "wd", "wv", "uv"):
        assert abs(row["total"][key] / old["total"][key] - 1) < 1e-11
    for name, part in row["families"].items():
        assert part["N"] == old["families"][name]["N"]
        for key, val in part["closure"].items():
            ref = old["families"][name]["closure"][key]
            scale = max(abs(old["families"][name]["direct"][key]), abs(ref))
            assert abs(val - ref) < 2e-8 * scale, (name, key, val, ref)
    for key in ("G3", "F3", "A3"):
        assert abs(row["closure"][key] - old["constants_closure"][key]) < 1e-7 * max(1.0, abs(old["constants_closure"][key]))


def build_args(**kw):
    base = dict(omega_s=4, omega=1, omega_family=[], rungs=["5"], rung_omega=1, rung_omega_family=[], po_d_omega=0,
                spectator=[], families=None, order=6, plain=False, chunk=10000, workers=1, check3_prec=256, out=None)
    base.update(kw)
    return argparse.Namespace(**base)


@pytest.mark.slow
def test_a_small_row_built_here_passes_its_checks_and_agrees_with_the_closure_solves(monkeypatch):
    import el3_p_sym as sym
    seen = {}
    original = drv.sources

    def keep(state, bases, rule, **kw):
        seen.update(src=original(state, bases, rule, **kw), bases=bases)
        return seen["src"]

    monkeypatch.setattr(drv, "sources", keep)
    row = drv.build(build_args(workers=2))
    ch = drv.checks(row)
    assert ch["norm"] < 1e-7 and ch["check1"] < 1e-7 and ch["check3"] < 1e-9
    assert ch["negative_omegas"]["Se"] == 1 and sum(ch["negative_omegas"].values()) == 1
    assert ch["reference"]["overlap"] > 0.999
    # check 7 (run 21): every family carries the noise of its source vectors, and on these small, well
    # conditioned families rounding-sized errors change no reading by more than 1e-9
    for name, part in row["families"].items():
        nz = part["noise"]
        assert nz["eps"] == drv.NOISE_EPS and nz["draws"] == drv.NOISE_DRAWS and len(nz["rms"]["kPt"]) == len(drv.KGRID)
        assert 0 < max(nz["rms"]["kPt"]) < 1e-9 and 0 < nz["rms"]["fitted_LW_G9"] < 1e-9, (name, nz["rms"])
        assert nz["largest"]["E0_3000"] >= nz["rms"]["E0_3000"] > 0
    assert 0 < ch["noise_kPt"] < 1e-9 and 0 < ch["noise_fitted_LW_G9"] < 6e-9
    # the same closures by el3_p_sym's route (512-bit solves with the exact overlap) from the row's own vectors
    src, bases = seen["src"], seen["bases"]
    assert bases == drv.families(1, ["5"], 1, 0)
    for name, basis in bases.items():
        which = sym.SYMMETRIC_PAIRS if name in sym.FACTOR else sym.VECTOR_PAIRS
        vectors = {k: src["vectors"][k][name] for k in {x for pair in which.values() for x in pair}}
        found = sym.closures(name, sym.exact_overlap(name, basis), vectors, which,
                             contraction=sym.contraction_of(name, basis))
        for key in row["families"][name]["closure"]:
            assert abs(found[key] / src["norm"] - row["families"][name]["closure"][key]) < 1e-9 * max(
                1.0, abs(row["families"][name]["direct"][key])), (name, key)


@pytest.mark.slow
def test_sources_on_two_workers_equal_the_serial_ones():
    import quadrature as qd
    from states import solve_state
    st = solve_state("2^3P", 4)
    bases = drv.families(1, ["5"], 1, 0)
    rule = tuple(a[:60000] for a in qd.symmetric_rule(6)[:4])
    one = drv.sources(st, bases, rule, workers=1)
    two = drv.sources(st, bases, rule, workers=2, chunk=7000)
    assert one["points"] == two["points"] == 60000
    for key in ("norm", "tt", "SS", "tS", "wd", "uv", "L2"):
        assert abs(one[key] - two[key]) < 1e-11 * abs(one[key])
    for name, per in one["vectors"].items():
        for fam, v in per.items():
            assert np.max(np.abs(v - two["vectors"][name][fam])) < 1e-10 * np.max(np.abs(v))
