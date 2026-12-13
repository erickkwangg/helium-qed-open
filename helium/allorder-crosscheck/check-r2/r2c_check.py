#!/usr/bin/env python3
"""R2c: blind checker re-run of the H-B analysis. EXPLORATORY (DEVIATIONS.md D-002).

Written from these sources only:
  * the plan helium/approaches/A3_hb_analysis_plan.md as committed in 6c36296
    (sections cited as "plan 5.4" etc.);
  * the arXiv LaTeX sources of YPP22a (arXiv:2206.14161v1, file helike_new6.tex:
    eq1 line 930, eq3 line 942, eq4 line 952, eq4b line 959, eq6 line 972,
    eq7 line 977, E_h in the caption at line 1466) and YPP23 (arXiv:2211.17062v1,
    file helike_ma7_4.tex: c_1^(7,0)(2loop) line 537, eq:ma7nlog line 548,
    c_1^(8,1) line 559, eq:ma7nlogNRQED line 567);
  * the S6-checked CSV files in helium/allorder-crosscheck/data/.
It does not use R2's code, notes, results or claim, nor a3_design.py or its output.

All arithmetic is mpmath at 50 significant digits, repeated at 80 (gate I5).
Every decimal string is converted exactly (mpf of the string, never a float).

Run:  python3 helium/allorder-crosscheck/check-r2/r2c_check.py
Writes r2c_output.txt and r2c_results.json next to this file.
"""
import csv
import json
import re
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"

STATES = ["2^3S_1", "2^3P_0", "2^3P_2"]
# column of YPP22a Tables 1-3 for each state (jj-coupled labels, plan 2.1)
T123_COL = {"2^3S_1": "(1s2s)_1 = 2^3S_1",
            "2^3P_0": "(1s2p1/2)_0 = 2^3P_0",
            "2^3P_2": "(1s2p3/2)_2 = 2^3P_2"}
T4_ROW = {"2^3S_1": "2^3S_1", "2^3P_0": "2^3P_0", "2^3P_2": "2^3P_2"}
T5_ROW = {"2^3S_1": "2^3S", "2^3P_0": "2^3P_0", "2^3P_2": "2^3P_2"}
# YPP23 Table 2 columns (plan 2.1: one 2^3P column for E(7,2), used for both J)
Y23_C72 = {"2^3S_1": "2^3S E(7,2)/Z^6", "2^3P_0": "2^3P E(7,2)/Z^6",
           "2^3P_2": "2^3P E(7,2)/Z^6"}
Y23_C71 = {"2^3S_1": "2^3S E(7,1)/Z^6", "2^3P_0": "2^3P_0 E(7,1)/Z^6",
           "2^3P_2": "2^3P_2 E(7,1)/Z^6"}
Y23_C70 = {"2^3S_1": "2^3S E(7,0)/Z^6", "2^3P_0": "2^3P_0 E(7,0)/Z^6",
           "2^3P_2": "2^3P_2 E(7,0)/Z^6"}
DELTA1_COL = {"2^3S_1": "2^3S", "2^3P_0": "2^3P", "2^3P_2": "2^3P"}
DELTA_L0 = {"2^3S_1": 1, "2^3P_0": 0, "2^3P_2": 0}

ZS = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]
RANGES = {"A": [z for z in ZS if z <= 40],
          "B": [z for z in ZS if z <= 30],
          "C": [z for z in ZS if z <= 20]}
FORMS = ["F1", "F2", "F3", "F4", "G1", "G2"]
VARIANTS = [f"{r}-{f}" for r in "ABC" for f in FORMS]

ALPHA_INV_2018 = "137.035999084"   # plan 2.2, CODATA 2018
ALPHA_INV_2022 = "137.035999177"   # plan 7 (X4), CODATA 2022
EH_EV = "27.211386245988"          # plan 2.2; YPP22a caption, line 1466
WK_BOUND_GVP_Z40 = "1e-5"          # YPP22a Sec. IV: Wichmann-Kroll < 1e-5 in G_vpscr at Z = 40, n = 2

# Gap-sized deviations, plan 6.3 (numbers as printed there)
GAP_ALPHA7M_MHZ = "0.1361544"      # 1 alpha^7 m in MHz (plan 6.3)
DSTAR_SPEC = {
    # 2^3S_1: D* = -3.505/32, u = 0.384/32 (gap 3.505(384) alpha^7 m, claim P-001)
    "2^3S_1": ("-3.505", "0.384", None),
    # 2^3P: D* = -(0.497 MHz / 0.1361544 MHz)/32, u = (0.017 MHz / 0.1361544 MHz)/32
    "2^3P_0": ("-0.497", "0.017", "MHz"),
    "2^3P_2": ("-0.497", "0.017", "MHz"),
}
# Linear-sum alternative for u(D*) (plan 6.3): 0.0580 MHz (2^3S), 0.0222 MHz (2^3P)
USTAR_LINEAR_MHZ = {"2^3S_1": "0.0580", "2^3P_0": "0.0222", "2^3P_2": "0.0222"}


# ---------------------------------------------------------------- input ----
def read_csv(name):
    with open(DATA / name, newline="") as fh:
        return list(csv.DictReader(fh))


def half_unit(printed):
    """Half a unit in the last printed digit of a decimal string such as
    '-21.554 47', '0.01687' or '-0.48289(4)'."""
    s = printed.replace(" ", "").replace("\\,", "")
    s = re.sub(r"\(.*\)$", "", s)
    m = re.fullmatch(r"[-+]?\d+(?:\.(\d+))?", s)
    if not m:
        raise ValueError(f"cannot count decimals of {printed!r}")
    nd = len(m.group(1)) if m.group(1) else 0
    return mp.mpf(5) * mp.power(10, -(nd + 1))


def load_inputs():
    """Return the raw inputs as decimal strings (converted to mpf later, at the
    working precision)."""
    t1 = read_csv("YPP22a_table1_screened_self_energy.csv")
    t2 = read_csv("YPP22a_table2_screened_vacuum_polarization.csv")
    t3 = read_csv("YPP22a_table3_two_photon_exchange.csv")
    t4 = read_csv("YPP22a_table4_two_photon_coefficients.csv")
    t5 = read_csv("YPP22a_table5_expansion_coefficients.csv")
    y2 = read_csv("YPP23_table2_malpha7_coefficients.csv")
    yq = read_csv("YPP23_quoted_constants.csv")

    def pick(rows, row, col, variant=""):
        hits = [r for r in rows if r["row"] == row and r["column"] == col
                and r["variant"] == variant]
        if len(hits) != 1:
            raise KeyError((row, col, variant, len(hits)))
        return hits[0]

    inp = {"states": {}}
    for s in STATES:
        d = {"points": {}, "coulomb_Z20": {}}
        for z in ZS:
            r1 = pick(t1, f"Z = {z}", T123_COL[s])
            r2 = pick(t2, f"Z = {z}", T123_COL[s])
            r3 = pick(t3, f"Z = {z}", T123_COL[s])
            d["points"][z] = {
                "Gse": r1["value"], "u_Gse": r1["uncertainty"],
                "Gvp": r2["value"], "Gvp_printed": r2["printed"],
                "dE2ph": r3["value"], "u_dE2ph": r3["uncertainty"],
            }
            assert r2["uncertainty"] == "", "Table 2 prints no uncertainty"
            assert r1["uncertainty"] and r3["uncertainty"]
        r1c = pick(t1, "Z = 20", T123_COL[s], "Coulomb gauge")
        r3c = pick(t3, "Z = 20", T123_COL[s], "Coulomb gauge")
        d["coulomb_Z20"] = {"Gse": r1c["value"], "u_Gse": r1c["uncertainty"],
                            "dE2ph": r3c["value"], "u_dE2ph": r3c["uncertainty"]}
        coef = {}
        for c in ("a20", "a40"):
            r = pick(t4, T4_ROW[s], c)
            coef[c] = (r["value"], r["printed"], r["uncertainty"])
        for c in ("a51", "a50", "a61", "a60", "a72", "a71"):
            r = pick(t5, T5_ROW[s], c)
            coef[c] = (r["value"], r["printed"], r["uncertainty"])
        for key, col in (("c72", Y23_C72[s]), ("c71", Y23_C71[s]),
                         ("c70", Y23_C70[s])):
            r = pick(y2, "c_1", col)
            coef[key] = (r["value"], r["printed"], r["uncertainty"])
        r = pick(y2, "c_0", Y23_C70[s])
        coef["c0_70"] = (r["value"], r["printed"], r["uncertainty"])
        r = pick(yq, "delta_1, 1/Z coefficient of the Dirac delta matrix element",
                 DELTA1_COL[s])
        coef["delta1"] = (r["value"], r["printed"], r["uncertainty"])
        d["coef"] = coef
        # X7 inputs: every printed Z of YPP23 Table 2 for E(7,0)/Z^6
        x7 = []
        for r in y2:
            if r["column"] == Y23_C70[s] and r["row"].startswith("Z = "):
                x7.append((int(r["row"][4:]), r["value"], r["uncertainty"]))
        d["x7"] = sorted(x7)
        inp["states"][s] = d
    rb = [r for r in yq if r["row"].startswith("B_50")]
    assert len(rb) == 1
    inp["B50"] = (rb[0]["value"], rb[0]["printed"])
    # gate I1 bookkeeping: S6 covered every lead row (692); count ours
    nrows = {}
    for f in sorted(DATA.glob("*.csv")):
        nrows[f.name] = len(read_csv(f.name))
    inp["nrows"] = nrows
    return inp


# ---------------------------------------------------------------- fits -----
def basis(form, x, L):
    if form == "F1":
        return [1, x]
    if form == "F2":
        return [1, x, x**2]
    if form == "F3":
        return [1, x, x**2, x**3]
    if form == "F4":
        return [1, x, x**2, x**3, x**4]
    if form == "G1":
        return [1, x, x**2 * L]
    if form == "G2":
        return [1, x, x**2 * L**2]
    raise ValueError(form)


def wls_weights(rows, us):
    """Weighted least squares, weights 1/u^2. rows[i] = basis values at point i.
    Returns C (p x n) with parameters b = C y. Normal equations solved by LU in
    the working precision; exactness of the reproduction C A = 1 is checked."""
    n, p = len(rows), len(rows[0])
    w = [1 / u**2 for u in us]
    M = mp.matrix(p, p)
    for j in range(p):
        for k in range(p):
            M[j, k] = mp.fsum(rows[i][j] * w[i] * rows[i][k] for i in range(n))
    C = [[None] * n for _ in range(p)]
    for i in range(n):
        rhs = mp.matrix([rows[i][j] * w[i] for j in range(p)])
        col = mp.lu_solve(M, rhs)
        for j in range(p):
            C[j][i] = col[j]
    # check C A = identity
    for j in range(p):
        for k in range(p):
            v = mp.fsum(C[j][i] * rows[i][k] for i in range(n))
            target = 1 if j == k else 0
            assert abs(v - target) < mp.mpf(10) ** (-(mp.mp.dps - 15)), (j, k, v)
    return C


# ---------------------------------------------------------- classifiers ----
def verdict(D, U):
    if abs(D) <= U:
        return "agree"
    if abs(D) > 3 * U:
        return "disagree"
    return "in between"


def gap_test(D, Dstar, U, ustar):
    d, s = abs(D - Dstar), U + ustar
    if d <= s:
        return "gap-compatible"
    if d > 3 * s:
        return "gap-excluded"
    return "gap-undetermined"


def outcome(jv, jg):
    if jv == "disagree":
        return "O1" if jg == "gap-compatible" else "O2"
    if jv == "in between":
        return "O3" if jg == "gap-compatible" else "O4"
    return "O5" if jg == "gap-excluded" else "O6"


# ------------------------------------------------------------- analysis ----
def analyse(inp, dps, alpha_inv=ALPHA_INV_2018, coulomb_z20=False):
    """The whole plan at working precision dps. Returns a nested dict of mpf
    and strings."""
    with mp.workdps(dps):
        alpha = 1 / mp.mpf(alpha_inv)
        Eh = mp.mpf(EH_EV)
        k81 = mp.mpf(427) / 192 - mp.log(2)
        B50 = mp.mpf(inp["B50"][0])
        hB50 = half_unit(inp["B50"][1])
        res = {"states": {}}
        for s in STATES:
            d = inp["states"][s]
            cf = {k: mp.mpf(v[0]) for k, v in d["coef"].items()}
            # coefficient roundings h_k (plan 5.4)
            hk = {}
            for k in ("a20", "a40", "a51", "a50", "a60", "c72", "c71", "delta1"):
                val, printed, unc = d["coef"][k]
                hk[k] = mp.mpf(unc) if unc else half_unit(printed)
            dl0 = DELTA_L0[s]
            c81 = k81 * cf["delta1"]
            pts = {}
            for z in ZS:
                p = dict(d["points"][z])
                if coulomb_z20 and z == 20:
                    p.update(d["coulomb_Z20"])
                x = z * alpha
                L = mp.log(x**-2)
                Gse, uGse = mp.mpf(p["Gse"]), mp.mpf(p["u_Gse"])
                Gvp, hGvp = mp.mpf(p["Gvp"]), half_unit(p["Gvp_printed"])
                dE, udE = mp.mpf(p["dE2ph"]), mp.mpf(p["u_dE2ph"])
                eps = dE / Eh                                        # R1
                G2ph = (eps - cf["a20"] - x**2 * cf["a40"]) / x**3   # R1
                G2el = Gse + Gvp + G2ph                              # R2
                G7p = (G2el - cf["a51"] * L - cf["a50"]
                       - alpha * cf["a61"] * L - x * cf["a60"]) / x**2   # R3
                Gnlog = G7p - cf["c72"] * L**2 - cf["c71"] * L - c81 * x * L  # R4
                u = (uGse + hGvp) / x**2 + udE / (Eh * x**5)         # plan 4
                # derivatives of y = G_nlog with respect to the coefficients (plan 5.4)
                dy = {"a20": -x**-5, "a40": -x**-3, "a51": -L * x**-2,
                      "a50": -x**-2, "a60": -x**-1, "c72": -L**2, "c71": -L,
                      "delta1": -k81 * x * L}
                pts[z] = {"x": x, "L": L, "G2ph": G2ph, "G2elQED": G2el,
                          "G7p": G7p, "Gnlog": Gnlog, "u": u, "dy": dy,
                          "yprime_X2": Gnlog + cf["c71"] * L}
            T = cf["c70"] - (B50 / mp.pi**2) * (1 + mp.mpf(dl0) / 8)
            uT = mp.mpf(d["coef"]["c70"][2]) + hB50 * (1 + mp.mpf(dl0) / 8) / mp.pi**2
            # D* (plan 6.3)
            dsv, dsu, unit = DSTAR_SPEC[s]
            if unit == "MHz":
                Dstar = (mp.mpf(dsv) / mp.mpf(GAP_ALPHA7M_MHZ)) / 32
                ustar = (mp.mpf(dsu) / mp.mpf(GAP_ALPHA7M_MHZ)) / 32
            else:
                Dstar = mp.mpf(dsv) / 32
                ustar = mp.mpf(dsu) / 32
            ustar_lin = (mp.mpf(USTAR_LINEAR_MHZ[s]) / mp.mpf(GAP_ALPHA7M_MHZ)) / 32
            # every variant
            fits = {}
            for v in VARIANTS:
                rng, form = v.split("-")
                zs = RANGES[rng]
                rows = [basis(form, pts[z]["x"], pts[z]["L"]) for z in zs]
                us = [pts[z]["u"] for z in zs]
                ys = [pts[z]["Gnlog"] for z in zs]
                C = wls_weights(rows, us)
                b = [mp.fsum(C[j][i] * ys[i] for i in range(len(zs)))
                     for j in range(len(rows[0]))]
                # second code path for the same fit: QR least squares on the
                # weighted system (rows and data divided by u_i)
                Aw = mp.matrix([[rows[i][j] / us[i] for j in range(len(rows[0]))]
                                for i in range(len(zs))])
                yw = mp.matrix([ys[i] / us[i] for i in range(len(zs))])
                bq, _ = mp.qr_solve(Aw, yw)
                assert abs(bq[0] - b[0]) <= mp.mpf(10) ** (-(mp.mp.dps - 20)) * max(1, abs(b[0])), v
                c0 = C[0]
                u_data = mp.fsum(abs(c0[i]) * us[i] for i in range(len(zs)))
                u_quad = mp.sqrt(mp.fsum((c0[i] * us[i])**2 for i in range(len(zs))))
                u_coef = mp.fsum(
                    abs(mp.fsum(c0[i] * pts[z]["dy"][k] for i, z in enumerate(zs))) * hk[k]
                    for k in hk)
                resid = [ys[i] - mp.fsum(b[j] * rows[i][j] for j in range(len(b)))
                         for i in range(len(zs))]
                chi2 = mp.fsum((resid[i] / us[i])**2 for i in range(len(zs)))
                fits[v] = {"b0": b[0], "b": b, "c": c0, "u_data": u_data,
                           "u_quad": u_quad, "u_coef": u_coef, "chi2": chi2,
                           "dof": len(zs) - len(rows[0]), "zs": zs,
                           "U_min": u_data + u_coef + uT,
                           "U_min_quad": u_quad + u_coef + uT}
            # Wichmann-Kroll (plan 2.1): bound in G at each point, B = 1e-5 / x40^2
            x40 = 40 * alpha
            Bwk = mp.mpf(WK_BOUND_GVP_Z40) / x40**2
            cA = fits["A-F2"]["c"]
            zsA = fits["A-F2"]["zs"]
            wk_smooth = {k: Bwk * abs(mp.fsum(cA[i] * (pts[z]["x"] / x40)**k
                                              for i, z in enumerate(zsA)))
                         for k in range(5)}
            wk_worst = Bwk * mp.fsum(abs(ci) for ci in cA)
            # X2: free single logarithm, range A, b_L L + b0 + b1 x
            rows = [[pts[z]["L"], 1, pts[z]["x"]] for z in RANGES["A"]]
            us = [pts[z]["u"] for z in RANGES["A"]]
            ys = [pts[z]["yprime_X2"] for z in RANGES["A"]]
            C = wls_weights(rows, us)
            bL = mp.fsum(C[0][i] * ys[i] for i in range(len(ys)))
            uL = mp.fsum(abs(C[0][i]) * us[i] for i in range(len(ys)))
            uLq = mp.sqrt(mp.fsum((C[0][i] * us[i])**2 for i in range(len(ys))))
            u71 = mp.mpf(d["coef"]["c71"][2])
            x2 = {"b_L": bL, "u_data_lin": uL, "u_data_quad": uLq,
                  "b_L_minus_c71": bL - cf["c71"], "u_c71": u71,
                  "consistent": bool(abs(bL - cf["c71"]) <= uL + u71)}
            # X7: target check from YPP23 Table 2 alone
            x7 = {}
            c0_70 = cf["c0_70"]
            Zs7 = [t[0] for t in d["x7"]]
            y7 = [z * (mp.mpf(v) - c0_70) for z, v, _ in d["x7"]]
            u7 = [z * mp.mpf(uu) for z, _, uu in d["x7"]]
            for K in (2, 3, 4):
                rows = [[mp.mpf(1)] + [mp.mpf(z)**-k for k in range(1, K + 1)] for z in Zs7]
                C = wls_weights(rows, u7)
                b = [mp.fsum(C[j][i] * y7[i] for i in range(len(y7))) for j in range(K + 1)]
                ud = mp.fsum(abs(C[0][i]) * u7[i] for i in range(len(y7)))
                chi2 = mp.fsum(((y7[i] - mp.fsum(b[j] * rows[i][j] for j in range(K + 1))) / u7[i])**2
                               for i in range(len(y7)))
                lo, hi = b[0] - ud, b[0] + ud
                plo, phi = cf["c70"] - mp.mpf(d["coef"]["c70"][2]), cf["c70"] + mp.mpf(d["coef"]["c70"][2])
                x7[K] = {"c1": b[0], "u_data": ud, "chi2": chi2, "dof": len(y7) - K - 1,
                         "overlaps_printed": bool(lo <= phi and plo <= hi)}
            x7["Zs"] = Zs7
            res["states"][s] = {"points": pts, "fits": fits, "T": T, "u_T": uT,
                                "c70": cf["c70"], "c2loop": (B50 / mp.pi**2) * (1 + mp.mpf(dl0) / 8),
                                "Dstar": Dstar, "ustar": ustar, "ustar_lin": ustar_lin,
                                "wk_smooth": wk_smooth, "wk_worst": wk_worst, "wk_B": Bwk,
                                "X2": x2, "X7": x7, "hk": hk, "coef": cf, "c81": c81}

        # ---- admissible sets (plan 5.3; X1 rule in plan 7)
        def admissible(key):
            out = []
            for v in VARIANTS:
                if all(res["states"][s]["fits"][v][key] <= abs(res["states"][s]["Dstar"]) / 2
                       for s in STATES):
                    out.append(v)
            return out
        V = admissible("U_min")
        VX1 = admissible("U_min_quad")
        res["V"], res["V_X1"] = V, VX1

        # ---- primary analysis and X1
        def run_rule(udata_key, Vset):
            Vp = sorted(set(Vset) | {"A-F1", "A-F2"}, key=VARIANTS.index)
            per = {}
            for s in STATES:
                r = res["states"][s]
                f = r["fits"]
                b0 = f["A-F2"]["b0"]
                spread = max(f[v]["b0"] for v in Vp) - min(f[v]["b0"] for v in Vp)
                twice = 2 * abs(f["A-F2"]["b0"] - f["A-F1"]["b0"])
                u_model = max(twice, spread)
                u_data = f["A-F2"][udata_key]
                U = u_data + f["A-F2"]["u_coef"] + u_model + r["u_T"]
                D = b0 - r["T"]
                per[s] = {"b0": b0, "D": D, "U": U, "u_data": u_data,
                          "u_coef": f["A-F2"]["u_coef"], "u_model": u_model,
                          "u_model_twice_F2_F1": twice, "u_model_spread": spread,
                          "u_T": r["u_T"], "T": r["T"],
                          "verdict": verdict(D, U),
                          "gap": gap_test(D, r["Dstar"], U, r["ustar"]),
                          "Dstar": r["Dstar"], "ustar": r["ustar"],
                          "abs_D_over_U": abs(D) / U}
            Dbar = mp.fsum(per[s]["D"] for s in STATES) / 3
            Ubar = mp.fsum(per[s]["U"] for s in STATES) / 3
            Dsbar = mp.fsum(per[s]["Dstar"] for s in STATES) / 3
            usbar = mp.fsum(per[s]["ustar"] for s in STATES) / 3
            jv = verdict(Dbar, Ubar)
            jg = gap_test(Dbar, Dsbar, Ubar, usbar)
            signs = {mp.sign(per[s]["D"]) for s in STATES}
            joint = {"Dbar": Dbar, "Ubar": Ubar, "Dstar_bar": Dsbar, "ustar_bar": usbar,
                     "verdict": jv, "gap": jg, "outcome": outcome(jv, jg),
                     "same_sign": len(signs) == 1, "Vprime": Vp}
            return {"per_state": per, "joint": joint}
        res["primary"] = run_rule("u_data", V)
        res["X1"] = run_rule("u_quad", VX1)

        # ---- WK worst case: would any classification change? (plan 2.1)
        prim = res["primary"]
        wk = {}
        changed = []
        for s in STATES:
            p = prim["per_state"][s]
            r = res["states"][s]
            U2 = p["U"] + r["wk_worst"]
            v2, g2 = verdict(p["D"], U2), gap_test(p["D"], r["Dstar"], U2, r["ustar"])
            wk[s] = {"U_plus_worst": U2, "verdict": v2, "gap": g2}
            if v2 != p["verdict"] or g2 != p["gap"]:
                changed.append(s)
        Ub2 = prim["joint"]["Ubar"] + mp.fsum(res["states"][s]["wk_worst"] for s in STATES) / 3
        jv2 = verdict(prim["joint"]["Dbar"], Ub2)
        jg2 = gap_test(prim["joint"]["Dbar"], prim["joint"]["Dstar_bar"], Ub2, prim["joint"]["ustar_bar"])
        wk["joint"] = {"Ubar_plus_worst": Ub2, "verdict": jv2, "gap": jg2, "outcome": outcome(jv2, jg2)}
        if (jv2, jg2) != (prim["joint"]["verdict"], prim["joint"]["gap"]):
            changed.append("joint")
        wk["changed"] = changed
        res["WK"] = wk

        # ---- design numbers (plan 8): independent of the data values
        des = {}
        for s in STATES:
            f = res["states"][s]["fits"]["A-F2"]
            r = res["states"][s]
            des[s] = {"u_data": f["u_data"], "u_coef": f["u_coef"], "u_T": r["u_T"],
                      "U_min": f["U_min"], "absDstar_over_Umin": abs(r["Dstar"]) / f["U_min"],
                      "u_quad": f["u_quad"], "U_min_quad": f["U_min_quad"]}
        Um = mp.fsum(des[s]["U_min"] for s in STATES) / 3
        Umq = mp.fsum(des[s]["U_min_quad"] for s in STATES) / 3
        Ds = mp.fsum(res["states"][s]["Dstar"] for s in STATES) / 3
        us_ = mp.fsum(res["states"][s]["ustar"] for s in STATES) / 3
        usl = mp.fsum(res["states"][s]["ustar_lin"] for s in STATES) / 3

        def thresholds(Ub, ubs):
            return {
                "Ubar_min": Ub,
                "disagree_needs_absDbar_above": 3 * Ub,
                "O1_window_lo": Ds - Ub - ubs,
                "O1_window_hi": min(-3 * Ub, Ds + Ub + ubs),
                "O1_window_closes_at_Ubar": (abs(Ds) + ubs) / 2,
                "O1_window_closes_at_mean_umodel": (abs(Ds) + ubs) / 2 - Ub,
                "O5_needs_Ubar_below": (abs(Ds) - 3 * ubs) / 2,
                "O5_possible": bool(Ub < (abs(Ds) - 3 * ubs) / 2),
                "separate_needs_Ubar_below": (abs(Ds) - ubs) / 2,
                "separate_needs_mean_umodel_below": (abs(Ds) - ubs) / 2 - Ub,
            }
        des["joint"] = {"Dstar_bar": Ds, "ustar_bar": us_, "ustar_bar_linear": usl,
                        "linear": thresholds(Um, us_),
                        "quadrature_X1": thresholds(Umq, us_),
                        "linear_ustar": thresholds(Um, usl)}
        res["design"] = des
        res["alpha"] = alpha
        return res


# --------------------------------------------------------------- gates -----
def gates(inp, r50):
    out = {}
    # I1: S6 passed with 0 differences over all 692 lead values
    total = sum(inp["nrows"].values())
    s6 = (HERE.parent / "compare_hb_transcriptions_output.txt").read_text()
    m = re.search(r"values in both: (\d+); differences: (\d+)", s6)
    i1 = bool(m and int(m.group(1)) == total == 692 and int(m.group(2)) == 0
              and "lead only (not in the checker's files): 0" in s6
              and inp["nrows"]["YPP23_table2_malpha7_coefficients.csv"] > 0
              and inp["nrows"]["YPP23_quoted_constants.csv"] == 3)
    out["I1"] = {"pass": i1, "rows_in_data": total,
                 "s6_compared": int(m.group(1)) if m else None,
                 "s6_differences": int(m.group(2)) if m else None}
    with mp.workdps(50):
        i2, i3, i4 = [], [], []
        for s in STATES:
            c = inp["states"][s]["coef"]
            a72p, c72p = c["a72"][1], c["c72"][1]
            dev = abs(-mp.mpf(c["delta1"][0]) / mp.pi - mp.mpf(c["c72"][0]))
            i2.append({"state": s, "a72": a72p, "c72": c72p, "equal_as_printed": a72p == c72p,
                       "abs(-delta1/pi - c72)": dev, "pass": a72p == c72p and dev <= mp.mpf("1e-6")})
            diff = abs(mp.mpf(c["a71"][0]) - mp.mpf(c["c71"][0]))
            lim = mp.mpf("0.00005") + mp.mpf(c["c71"][2])
            i3.append({"state": s, "a71": c["a71"][1], "c71": c["c71"][1], "diff": diff,
                       "limit": lim, "pass": diff <= lim})
            pF, pC = inp["states"][s]["points"][20], inp["states"][s]["coulomb_Z20"]
            dse = abs(mp.mpf(pF["Gse"]) - mp.mpf(pC["Gse"]))
            lse = mp.mpf(pF["u_Gse"]) + mp.mpf(pC["u_Gse"])
            d2p = abs(mp.mpf(pF["dE2ph"]) - mp.mpf(pC["dE2ph"]))
            l2p = mp.mpf(pF["u_dE2ph"]) + mp.mpf(pC["u_dE2ph"])
            i4.append({"state": s, "Gse_diff": dse, "Gse_limit": lse,
                       "dE2ph_diff": d2p, "dE2ph_limit": l2p,
                       "pass": dse <= lse and d2p <= l2p})
    out["I2"] = {"pass": all(t["pass"] for t in i2), "rows": i2}
    out["I3"] = {"pass": all(t["pass"] for t in i3), "rows": i3}
    out["I4"] = {"pass": all(t["pass"] for t in i4), "rows": i4}
    return out


def flatten(obj, prefix=""):
    """All mpf leaves of a result dict, with their paths (for gate I5)."""
    out = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.update(flatten(v, f"{prefix}/{k}"))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            out.update(flatten(v, f"{prefix}[{i}]"))
    elif isinstance(obj, mp.mpf):
        out[prefix] = obj
    return out


def gate_i5(r50, r80):
    f50, f80 = flatten(r50), flatten(r80)
    assert f50.keys() == f80.keys()
    worst, worst_key = mp.mpf(0), None
    with mp.workdps(100):
        for k in f50:
            q, qq = mp.mpf(f50[k]), mp.mpf(f80[k])
            rel = abs(q - qq) / max(1, abs(qq))
            if rel > worst:
                worst, worst_key = rel, k
    # classifications must be identical too
    same = True
    for rule in ("primary", "X1"):
        for s in STATES:
            for key in ("verdict", "gap"):
                same &= r50[rule]["per_state"][s][key] == r80[rule]["per_state"][s][key]
        for key in ("verdict", "gap", "outcome"):
            same &= r50[rule]["joint"][key] == r80[rule]["joint"][key]
    same &= r50["V"] == r80["V"] and r50["V_X1"] == r80["V_X1"]
    return {"pass": bool(worst <= mp.mpf("1e-20")) and same, "n_quantities": len(f50),
            "max_scaled_diff": worst, "where": worst_key, "classifications_identical": same}


# -------------------------------------------------------------- output -----
def fmt(v, n=6):
    return mp.nstr(v, n, strip_zeros=False, min_fixed=-30, max_fixed=30)


def to_json(obj):
    if isinstance(obj, dict):
        return {str(k): to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_json(v) for v in obj]
    if isinstance(obj, mp.mpf):
        return mp.nstr(obj, 30)
    return obj


def main():
    inp = load_inputs()
    r50 = analyse(inp, 50)
    r80 = analyse(inp, 80)
    g = gates(inp, r50)
    g["I5"] = gate_i5(r50, r80)
    x4 = analyse(inp, 50, alpha_inv=ALPHA_INV_2022)
    x6 = analyse(inp, 50, coulomb_z20=True)
    with mp.workdps(50):
        X4 = {s: {"delta_b0": {v: x4["states"][s]["fits"][v]["b0"] - r50["states"][s]["fits"][v]["b0"]
                               for v in VARIANTS},
                  "delta_D_primary": x4["primary"]["per_state"][s]["D"] - r50["primary"]["per_state"][s]["D"]}
              for s in STATES}
        X4["max_abs_delta_b0"] = max(abs(X4[s]["delta_b0"][v]) for s in STATES for v in VARIANTS)
        X6 = {s: {"b0_A_F2": x6["states"][s]["fits"]["A-F2"]["b0"],
                  "D": x6["states"][s]["fits"]["A-F2"]["b0"] - r50["states"][s]["T"],
                  "change_b0": x6["states"][s]["fits"]["A-F2"]["b0"] - r50["states"][s]["fits"]["A-F2"]["b0"],
                  "u_Z20_feynman": r50["states"][s]["points"][20]["u"],
                  "u_Z20_coulomb": x6["states"][s]["points"][20]["u"]}
              for s in STATES}
        pr = r50["primary"]
        X5 = {"same_sign": pr["joint"]["same_sign"],
              "all_1_lt_absD_over_U_le_3": all(1 < pr["per_state"][s]["abs_D_over_U"] <= 3 for s in STATES)}

    r = r50
    L = []
    w = L.append
    w("# R2c: blind re-run of the H-B analysis (A3 plan, 6c36296). EXPLORATORY (DEVIATIONS.md D-002).")
    w("# Output of helium/allorder-crosscheck/check-r2/r2c_check.py. mpmath, 50 digits (checked at 80).")
    w("# Units: G_2ph, G_2elQED in m alpha^2 (Z alpha)^3; G7+, G_nlog, D, U in m alpha^2 (Z alpha)^5.")
    w("")
    w("## Gates (plan 2.4)")
    w(f"I1  S6 passed: {g['I1']['pass']}  (rows in data files {g['I1']['rows_in_data']}, "
      f"S6 compared {g['I1']['s6_compared']}, differences {g['I1']['s6_differences']})")
    for t in g["I2"]["rows"]:
        w(f"I2  {t['state']}: a72 {t['a72']} vs c1(7,2) {t['c72']} equal as printed: {t['equal_as_printed']}; "
          f"|-delta1/pi - c1(7,2)| = {fmt(t['abs(-delta1/pi - c72)'], 3)} (<= 1e-6): {t['pass']}")
    for t in g["I3"]["rows"]:
        w(f"I3  {t['state']}: |a71 - c1(7,1)| = |{t['a71']} - ({t['c71']})| = {fmt(t['diff'], 3)} "
          f"<= {fmt(t['limit'], 3)}: {t['pass']}")
    for t in g["I4"]["rows"]:
        w(f"I4  {t['state']} Z=20: |G_sescr F - C| = {fmt(t['Gse_diff'], 3)} <= {fmt(t['Gse_limit'], 3)}; "
          f"|dE_2ph F - C| = {fmt(t['dE2ph_diff'], 3)} eV <= {fmt(t['dE2ph_limit'], 3)}: {t['pass']}")
    w(f"I5  50 vs 80 digits: {g['I5']['n_quantities']} quantities, max |q-q'|/max(1,|q'|) = "
      f"{fmt(g['I5']['max_scaled_diff'], 3)} (at {g['I5']['where']}); classifications identical: "
      f"{g['I5']['classifications_identical']}; pass: {g['I5']['pass']}")
    all_pass = all(g[k]["pass"] for k in ("I1", "I2", "I3", "I4", "I5"))
    w(f"All gates pass: {all_pass}")
    w("")
    w("## Reconstruction (plan 3, 4), per state and Z")
    for s in STATES:
        w(f"### {s}")
        w(f"{'Z':>3} {'x=Z alpha':>12} {'G_2ph':>14} {'G_2elQED':>14} {'G7+':>12} {'G_nlog':>12} {'u_i':>10}")
        for z in ZS:
            p = r["states"][s]["points"][z]
            w(f"{z:>3} {fmt(p['x'], 8):>12} {fmt(p['G2ph'], 9):>14} {fmt(p['G2elQED'], 9):>14} "
              f"{fmt(p['G7p'], 7):>12} {fmt(p['Gnlog'], 7):>12} {fmt(p['u'], 4):>10}")
    w("")
    w("## Targets (plan 6.1) and gap-sized deviations (plan 6.3)")
    for s in STATES:
        st = r["states"][s]
        w(f"{s}: c1(7,0) = {fmt(st['c70'], 4)}, c1(7,0)(2loop) = {fmt(st['c2loop'], 7)}, "
          f"T = {fmt(st['T'], 7)}, u_T = {fmt(st['u_T'], 4)}; D* = {fmt(st['Dstar'], 4)}, "
          f"u(D*) = {fmt(st['ustar'], 3)} (linear-sum alternative {fmt(st['ustar_lin'], 3)})")
    w("")
    w("## Design numbers (plan 5.3, 8): from the Z grid and the uncertainties only")
    w(f"{'state':<7} {'u_data(A-F2)':>12} {'u_coef':>8} {'u_T':>8} {'U_min':>8} {'|D*|/U_min':>10} {'quad u_data':>11} {'quad U_min':>10}")
    for s in STATES:
        d = r["design"][s]
        w(f"{s:<7} {fmt(d['u_data'], 4):>12} {fmt(d['u_coef'], 3):>8} {fmt(d['u_T'], 3):>8} "
          f"{fmt(d['U_min'], 4):>8} {fmt(d['absDstar_over_Umin'], 3):>10} {fmt(d['u_quad'], 4):>11} "
          f"{fmt(d['U_min_quad'], 4):>10}")
    dj = r["design"]["joint"]
    w(f"D*bar = {fmt(dj['Dstar_bar'], 4)}, u*bar = {fmt(dj['ustar_bar'], 3)} (linear-sum u*bar {fmt(dj['ustar_bar_linear'], 3)})")
    for key, label in (("linear", "linear rule"), ("quadrature_X1", "quadrature (X1)"),
                       ("linear_ustar", "linear rule, linear-sum u(D*)")):
        t = dj[key]
        w(f"[{label}] Ubar_min = {fmt(t['Ubar_min'], 4)}; disagree needs |Dbar| > {fmt(t['disagree_needs_absDbar_above'], 4)}; "
          f"O1 window (u_model = 0): [{fmt(t['O1_window_lo'], 4)}, {fmt(t['O1_window_hi'], 4)}); "
          f"O1 window closes at Ubar = {fmt(t['O1_window_closes_at_Ubar'], 4)} (mean u_model {fmt(t['O1_window_closes_at_mean_umodel'], 3)}); "
          f"O5 needs Ubar < {fmt(t['O5_needs_Ubar_below'], 4)} (possible: {t['O5_possible']}); "
          f"0 and D* separate if Ubar < {fmt(t['separate_needs_Ubar_below'], 4)} (mean u_model < {fmt(t['separate_needs_mean_umodel_below'], 3)})")
    w("U_min of every variant (linear | quadrature), and |D*|/2:")
    for s in STATES:
        w(f"  {s}: |D*|/2 = {fmt(abs(r['states'][s]['Dstar']) / 2, 4)}")
        w("    " + "; ".join(f"{v} {fmt(r['states'][s]['fits'][v]['U_min'], 3)} | {fmt(r['states'][s]['fits'][v]['U_min_quad'], 3)}"
                            for v in VARIANTS))
    w(f"V (plan 5.3 rule)      = {{{', '.join(r['V'])}}}")
    w(f"V(X1) (quadrature rule) = {{{', '.join(r['V_X1'])}}}")
    w("")
    for rule, title in (("primary", "Primary analysis (plan 5.4, 6): A-F2, linear rule"),
                        ("X1", "X1: quadrature u_data, V(X1) (exploratory)")):
        rr = r[rule]
        w(f"## {title}")
        w(f"u_model spread over V' = {{{', '.join(rr['joint']['Vprime'])}}}")
        w(f"{'state':<7} {'b0':>10} {'T':>9} {'D':>10} {'u_data':>8} {'u_coef':>8} {'u_model':>8} {'(2|F2-F1|':>10} {'spread)':>8} {'u_T':>8} {'U':>8} {'|D|/U':>6} {'verdict':>11} {'gap test':>17}")
        for s in STATES:
            p = rr["per_state"][s]
            w(f"{s:<7} {fmt(p['b0'], 6):>10} {fmt(p['T'], 7):>9} {fmt(p['D'], 5):>10} {fmt(p['u_data'], 4):>8} "
              f"{fmt(p['u_coef'], 3):>8} {fmt(p['u_model'], 4):>8} {fmt(p['u_model_twice_F2_F1'], 4):>10} "
              f"{fmt(p['u_model_spread'], 4):>8} {fmt(p['u_T'], 3):>8} {fmt(p['U'], 4):>8} {fmt(p['abs_D_over_U'], 3):>6} "
              f"{p['verdict']:>11} {p['gap']:>17}")
        j = rr["joint"]
        w(f"Joint: Dbar = {fmt(j['Dbar'], 5)}, Ubar = {fmt(j['Ubar'], 4)}, D*bar = {fmt(j['Dstar_bar'], 4)}, "
          f"u*bar = {fmt(j['ustar_bar'], 3)}; verdict: {j['verdict']}; gap test: {j['gap']}; "
          f"OUTCOME: {j['outcome']}; all three D_s same sign: {j['same_sign']}")
        w("")
    w("## Wichmann-Kroll check (plan 2.1), A-F2")
    for s in STATES:
        st = r["states"][s]
        w(f"{s}: bound per point B = {fmt(st['wk_B'], 4)}; smooth B (x/x40)^k shift of b0, k=0..4: "
          + ", ".join(fmt(st['wk_smooth'][k], 3) for k in range(5))
          + f"; worst case B*sum|c_i| = {fmt(st['wk_worst'], 3)}")
    w("With U_s + worst case: " + "; ".join(
        f"{s} {r['WK'][s]['verdict']}, {r['WK'][s]['gap']}" for s in STATES)
      + f"; joint {r['WK']['joint']['verdict']}, {r['WK']['joint']['gap']}, {r['WK']['joint']['outcome']}."
      + f" Classifications changed: {r['WK']['changed'] or 'none'}")
    w("")
    w("## X2: free single logarithm, range A, y' = b_L L + b0 + b1 x")
    for s in STATES:
        x2 = r["states"][s]["X2"]
        w(f"{s}: b_L = {fmt(x2['b_L'], 5)}, u_data(b_L) linear {fmt(x2['u_data_lin'], 3)}, quadrature "
          f"{fmt(x2['u_data_quad'], 3)}; b_L - c1(7,1) = {fmt(x2['b_L_minus_c71'], 4)} "
          f"-> {'consistent' if x2['consistent'] else 'inconsistent'}")
    w("")
    w("## X3: every form on every range")
    w(f"{'state':<7} {'variant':<5} {'b0':>10} {'u_data':>9} {'quad':>9} {'chi2':>10} {'dof':>3}")
    for s in STATES:
        for v in VARIANTS:
            f = r["states"][s]["fits"][v]
            w(f"{s:<7} {v:<5} {fmt(f['b0'], 6):>10} {fmt(f['u_data'], 4):>9} {fmt(f['u_quad'], 4):>9} "
              f"{fmt(f['chi2'], 4):>10} {f['dof']:>3}")
    w("")
    w("## X4: alpha^-1 = 137.035999177 (CODATA 2022)")
    for s in STATES:
        w(f"{s}: change of D (primary) = {fmt(X4[s]['delta_D_primary'], 3)}; largest |change of b0| over 18 variants = "
          f"{fmt(max(abs(X4[s]['delta_b0'][v]) for v in VARIANTS), 3)}")
    w(f"max over all 54: {fmt(X4['max_abs_delta_b0'], 3)} (below 1e-6: {X4['max_abs_delta_b0'] < mp.mpf('1e-6')})")
    over = [(s, v, X4[s]["delta_b0"][v]) for s in STATES for v in VARIANTS
            if abs(X4[s]["delta_b0"][v]) >= mp.mpf("1e-6")]
    w("variants with |change of b0| >= 1e-6 (the plan expected all below): "
      + ("; ".join(f"{s} {v} {fmt(d, 3)}" for s, v, d in over) or "none"))
    w(f"primary D changes below 1e-6 for all three states: "
      f"{all(abs(X4[s]['delta_D_primary']) < mp.mpf('1e-6') for s in STATES)}")
    w("")
    w("## X5: YPP23's description")
    w(f"same sign for all three D_s: {X5['same_sign']}; 1 < |D_s|/U_s <= 3 for all three: {X5['all_1_lt_absD_over_U_le_3']}")
    w("")
    w("## X6: Coulomb gauge at Z = 20 (G_sescr, dE_2ph and their uncertainties)")
    for s in STATES:
        x = X6[s]
        w(f"{s}: b0(A-F2) = {fmt(x['b0_A_F2'], 6)}, D = {fmt(x['D'], 5)}, change of b0 = {fmt(x['change_b0'], 3)} "
          f"(u at Z=20: Feynman {fmt(x['u_Z20_feynman'], 4)}, Coulomb {fmt(x['u_Z20_coulomb'], 4)})")
    w("")
    w("## X7: target check from YPP23 Table 2 alone, y = Z [E(7,0)/Z^6 - c0] = c1 + sum_k d_k Z^-k")
    for s in STATES:
        x7 = r["states"][s]["X7"]
        c1s = [x7[K]["c1"] for K in (2, 3, 4)]
        w(f"{s} (Z = {x7['Zs'][0]}..{x7['Zs'][-1]}, printed c1(7,0) = {fmt(r['states'][s]['c70'], 4)} "
          f"+- {inp['states'][s]['coef']['c70'][2]}):")
        for K in (2, 3, 4):
            t = x7[K]
            w(f"   K={K}: c1 = {fmt(t['c1'], 6)}, u_data = {fmt(t['u_data'], 3)}, chi2 = {fmt(t['chi2'], 4)} "
              f"(dof {t['dof']}), overlaps printed: {t['overlaps_printed']}")
        w(f"   spread (max - min) = {fmt(max(c1s) - min(c1s), 3)}")
    text = "\n".join(L) + "\n"
    (HERE / "r2c_output.txt").write_text(text)

    results = {
        "task": "R2c", "label": "exploratory (DEVIATIONS.md D-002)",
        "plan": "helium/approaches/A3_hb_analysis_plan.md @ 6c36296",
        "gates": g,
        "V": r["V"], "V_X1": r["V_X1"],
        "design": r["design"],
        "primary": r["primary"], "X1": r["X1"],
        "WK": r["WK"],
        "targets": {s: {"T": r["states"][s]["T"], "u_T": r["states"][s]["u_T"],
                        "Dstar": r["states"][s]["Dstar"], "ustar": r["states"][s]["ustar"]} for s in STATES},
        "points": {s: {str(z): {k: r["states"][s]["points"][z][k] for k in ("x", "G2ph", "G2elQED", "G7p", "Gnlog", "u")}
                       for z in ZS} for s in STATES},
        "X2": {s: r["states"][s]["X2"] for s in STATES},
        "X3": {s: {v: {k: r["states"][s]["fits"][v][k] for k in ("b0", "u_data", "u_quad", "u_coef", "chi2", "dof", "U_min", "U_min_quad")}
                   for v in VARIANTS} for s in STATES},
        "X4": X4, "X5": X5, "X6": X6,
        "X7": {s: {str(K): r["states"][s]["X7"][K] for K in (2, 3, 4)} for s in STATES},
        "wk": {s: {"B": r["states"][s]["wk_B"], "smooth": r["states"][s]["wk_smooth"],
                   "worst": r["states"][s]["wk_worst"]} for s in STATES},
    }
    (HERE / "r2c_results.json").write_text(json.dumps(to_json(results), indent=1, sort_keys=False) + "\n")
    print(text)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
