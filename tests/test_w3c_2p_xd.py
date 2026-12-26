"""W3c run 80: the rows' D-type term of P_pwf's delta psi part for 2³P from matrix elements of delta psi with Phi,
D = -T2 + X + Delta + F_H (helium/checks/w3c/he_2p_xd.py; NOTES.md section 96). Blind to the lead. The first test checks
the cross term X by its identity against a direct finite-part quadrature and against the electron-2 form, the delta
term at both nuclei, R = (H - E) Phi by Galerkin orthogonality and the predicted ln k coefficient; the other two read
the stored rows: their T2 and A1 equal run 77's and run 78's stored values (other code paths), the parts add up, the
change's own Vec equals the difference of the two delta psi's parts, and run 78's delta psi rows need a c ln k term."""
import json
import os
import sys

import mpmath as mp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)


def test_cross_term_identity_equals_direct_quadrature():
    import he_2p_xd as x
    res = x.check(2, n_sample=1)
    assert len(res["pairs"]) == 3
    for p in res["pairs"]:
        assert abs(p["xd"] / p["x1"] - 1) < 1e-9, p["prim"]                         # two routes, two integrators
        assert abs(p["x2"] - p["x1"]) < mp.mpf(10) ** -40 * abs(p["x1"]), p["prim"]  # exchange
        assert abs(p["c2"]) < 1e-12 and abs(p["c1"]) < 1e-10 * max(1.0, abs(float(p["x1"]))), p["prim"]
        assert abs(p["d2"] - p["d1"]) < mp.mpf(10) ** -40 * max(1, abs(p["d1"])), p["prim"]
    assert max(abs(g) for g in res["galerkin"]) < 1e-20        # R = (H - E) Phi is orthogonal to Phi's basis
    assert abs(res["phi_R"]) < mp.mpf(10) ** -40 and abs(res["phi_x"]) < mp.mpf(10) ** -40
    # the ln k / k^2 coefficient that delta psi's -(Z^2/2) ln r term predicts, (Z^3/2) 4 pi <delta3(r1) + delta3(r2)>
    dsum, per_rung, c_pred = x.delta_sum(4)
    assert abs(c_pred - mp.mpf("126.5667")) < mp.mpf("1e-3") and abs(per_rung - mp.mpf("350.917")) < mp.mpf("1e-2")


def test_lnk_term_in_stored_delta_psi_rows():
    # run 78's stored rows of the delta psi part itself: W(k) = k [k T_d - A1] needs a c ln k term (section 96),
    # c near 126.57 = (Z^3/2) 4 pi <delta3(r1) + delta3(r2)> on Phi(4); without it the fit's residual is 100 times larger
    import he_2p_xd as x
    fits = x.lnk_fits(names=("r2_w4_dense",), keys=("B0",))[("r2_w4_dense", "B0")]["fits"]
    assert len(fits) == 5
    for (lo, hi), (c, r1, r0) in fits.items():
        assert 125 < c < 140, (lo, hi)
        assert r1 < r0 / 50, (lo, hi)


def test_stored_rows_tie_to_runs_77_and_78():
    rows = json.load(open(os.path.join(HERE, "he_2p_xd_rows.json")))
    t2 = json.load(open(os.path.join(HERE, "he_2p_t2_rows.json")))
    t2p = json.load(open(os.path.join(HERE, "he_2p_t2_ladder_rows.json")))
    for om in ("4", "5", "6"):
        r = rows[om]
        a1 = json.load(open(os.path.join(HERE, "he_2p_pwf_ps_rows", f"r2_w{om}_dense.json")))["A1 direct"]
        for k in ("B0", "Bp", "A0", "Ap"):
            p = {q: mp.mpf(v) for q, v in r[k].items() if q in ("T2", "X", "Delta", "F_H", "D", "A1")}
            assert abs(p["D"] - (-p["T2"] + p["X"] + p["Delta"] + p["F_H"])) < mp.mpf(10) ** -15
            assert abs(p["A1"] - mp.mpf(a1[k])) < mp.mpf(10) ** -13, (om, k)        # run 78's A1 (he_2p_pwf)
            ref = t2[om] if k.endswith("0") else t2p[f"{om} r4 deg 3 c 1 + psteep r4 deg 3"]
            assert abs(p["T2"] - mp.mpf(ref["T2_" + k[0]])) < mp.mpf(10) ** -15, (om, k)   # run 77's T2 (t2_of)
        for form in ("B", "A"):
            d = {q: mp.mpf(v) for q, v in r["d" + form].items() if q in ("T2", "X", "Delta", "F_H", "A1")}
            for q, v in d.items():
                diff = mp.mpf(r[form + "p"][q]) - mp.mpf(r[form + "0"][q])
                assert abs(v - diff) < mp.mpf(10) ** -15, (om, form, q)
