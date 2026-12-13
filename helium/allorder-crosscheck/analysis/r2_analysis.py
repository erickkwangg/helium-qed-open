#!/usr/bin/env python3
"""R2: the H-B all-order cross-check, run before registration (exploratory, DEVIATIONS.md D-001).

This script runs the analysis fixed in helium/approaches/A3_hb_analysis_plan.md, as committed in
6c36296 (2026-12-12 23:31 UTC, before any data were fitted). "Section" below always means a
section of that plan. Nothing here changes the plan. The secondary analyses X1 to X7 are
exploratory and never change the outcome of section 6.

Inputs: only the S5 files in helium/allorder-crosscheck/data/ (blind-checked in S6, claim T-006):
YPP22a = Yerokhin, Patkos & Pachucki, Phys. Rev. A 106, 022815 (2022), arXiv:2206.14161v1,
Tables 1-5; YPP23 = the same authors, Phys. Rev. A 107, 012810 (2023), arXiv:2211.17062v1,
Table 2 and the constants quoted in its text.

Arithmetic (section 2.3): mpmath, 50 significant digits, repeated at 80 (gate I5). Every CSV
number is converted from its decimal string, never through a float. The `printed` field is used
only to count decimals for half a unit of the last digit.

Every number this script produces is an estimate in the sense of PREREGISTRATION.md section 2:
the uncertainties are the published numerical error estimates, propagated linearly (section 5.4).
Nothing here is certified.

Run from the repository root:
    python helium/allorder-crosscheck/analysis/r2_analysis.py
It prints the report (committed as r2_analysis_output.txt) and writes r2_results.json and
r2_gnlog.svg next to this file (or into the directory given by --outdir DIR).
"""

import csv
import json
import pathlib
import subprocess
import sys

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / "helium" / "allorder-crosscheck" / "data"
DESIGN = ROOT / "helium" / "approaches" / "a3_design.py"
DESIGN_OUTPUT = ROOT / "helium" / "approaches" / "a3_design_output.txt"
COMPARE = ROOT / "helium" / "allorder-crosscheck" / "compare_hb_transcriptions.py"

PLAN_COMMIT = "6c36296"

# Section 2.2 constants. X4 swaps in CODATA 2022.
ALPHA_INV = {"CODATA 2018": "137.035999084", "CODATA 2022": "137.035999177"}
E_H_EV = "27.211386245988"  # CODATA 2018 Hartree energy in eV, as YPP22a quotes it
DPS_MAIN, DPS_CHECK = 50, 80

T1 = "YPP22a_table1_screened_self_energy.csv"
T2 = "YPP22a_table2_screened_vacuum_polarization.csv"
T3 = "YPP22a_table3_two_photon_exchange.csv"
T4 = "YPP22a_table4_two_photon_coefficients.csv"
T5 = "YPP22a_table5_expansion_coefficients.csv"
T23 = "YPP23_table2_malpha7_coefficients.csv"
QC = "YPP23_quoted_constants.csv"

# Section 2.1: which rows and columns of each file belong to each state.
STATES = {
    "2^3S_1": dict(col="(1s2s)_1 = 2^3S_1", row4="2^3S_1", row5="2^3S", prefix="2^3S",
                   c72col="2^3S E(7,2)/Z^6", qc="2^3S", sp="S", zmax7=12),
    "2^3P_0": dict(col="(1s2p1/2)_0 = 2^3P_0", row4="2^3P_0", row5="2^3P_0", prefix="2^3P_0",
                   c72col="2^3P E(7,2)/Z^6", qc="2^3P", sp="P", zmax7=10),
    "2^3P_2": dict(col="(1s2p3/2)_2 = 2^3P_2", row4="2^3P_2", row5="2^3P_2", prefix="2^3P_2",
                   c72col="2^3P E(7,2)/Z^6", qc="2^3P", sp="P", zmax7=10),
}
Z_ALL = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]
RANGES = {"A": 40, "B": 30, "C": 20}  # section 5.2: Z from 10 to this value
FORMS = ["F1", "F2", "F3", "F4", "G1", "G2"]  # section 5.1
PRIMARY = ("A", "F2")  # section 5.3
COEFS = ["a20", "a40", "a51", "a50", "a60", "c1(7,2)", "c1(7,1)", "delta1"]  # section 5.4

# Section 6.3: gap-equivalent deviations (from A1, claim P-001). 1 alpha^7 m = 0.1361544 MHz.
UNIT_MHZ = "0.1361544"
# YPP22a Sec. IV: the omitted Wichmann-Kroll term is below 1e-5 in G_vpscr at Z = 40 (section 2.1).
WK_BOUND_VPSCR_Z40 = "1e-5"


def read_csv(name):
    with open(DATA / name, newline="") as fh:
        return list(csv.DictReader(fh))


RAW = {name: read_csv(name) for name in (T1, T2, T3, T4, T5, T23, QC)}


def pick(name, **match):
    """The single row of file `name` whose fields equal `match`."""
    rows = [r for r in RAW[name] if all(r[k] == v for k, v in match.items())]
    if len(rows) != 1:
        raise LookupError(f"{name}: {match} matches {len(rows)} rows")
    return rows[0]


def num(s):
    """A CSV decimal (or exact fraction such as 1/16) as an mpf at the current precision."""
    s = s.strip()
    if "/" in s:
        p, q = s.split("/")
        return mp.mpf(p) / mp.mpf(q)
    return mp.mpf(s)


def half_unit(printed):
    """Half a unit in the last printed digit (as `half_unit` in a3_design.py)."""
    s = printed.replace(" ", "").replace("\\,", "").split("(")[0]
    if "/" in s or "." not in s:
        return mp.mpf(0)  # exact entries such as 0 or 1/16
    return mp.mpf(5) * mp.mpf(10) ** (-(len(s.split(".")[1]) + 1))


def stated_or_half_unit(row):
    return num(row["uncertainty"]) if row["uncertainty"] else half_unit(row["printed"])


def d_star(sp):
    """(D*, u(D*)) of section 6.3; u(D*) in quadrature, as the plan fixes."""
    unit = mp.mpf(UNIT_MHZ)
    if sp == "S":
        return -mp.mpf("3.505") / 32, mp.mpf("0.384") / 32
    return -(mp.mpf("0.497") / unit) / 32, (mp.mpf("0.017") / unit) / 32


# ---------------------------------------------------------------------------------------------
# Section 2.1 inputs and section 3 reconstruction


def inputs(state, coulomb_z20=False):
    """All inputs of section 2.1 for one state, at the current precision.
    coulomb_z20: X6, take G_sescr and dE_2ph (and their uncertainties) at Z = 20 from the
    Coulomb-gauge rows; G_vpscr is unchanged (Table 2 has no Coulomb-gauge row)."""
    st = STATES[state]
    pts = []
    for z in Z_ALL:
        var = "Coulomb gauge" if (coulomb_z20 and z == 20) else ""
        se = pick(T1, row=f"Z = {z}", variant=var, column=st["col"])
        vp = pick(T2, row=f"Z = {z}", variant="", column=st["col"])
        tp = pick(T3, row=f"Z = {z}", variant=var, column=st["col"])
        pts.append(dict(z=z, se=num(se["value"]), u_se=num(se["uncertainty"]),
                        vp=num(vp["value"]), h_vp=half_unit(vp["printed"]),
                        e2ph=num(tp["value"]), u_2ph=num(tp["uncertainty"])))
    coef = {}
    for name, f, row, col in (("a20", T4, st["row4"], "a20"), ("a40", T4, st["row4"], "a40"),
                              ("a51", T5, st["row5"], "a51"), ("a50", T5, st["row5"], "a50"),
                              ("a61", T5, st["row5"], "a61"), ("a60", T5, st["row5"], "a60"),
                              ("a72", T5, st["row5"], "a72"), ("a71", T5, st["row5"], "a71")):
        r = pick(f, row=row, column=col)
        coef[name] = (num(r["value"]), stated_or_half_unit(r))
    for name, col in (("c1(7,2)", st["c72col"]), ("c1(7,1)", st["prefix"] + " E(7,1)/Z^6"),
                      ("c1(7,0)", st["prefix"] + " E(7,0)/Z^6")):
        r = pick(T23, row="c_1", column=col)
        coef[name] = (num(r["value"]), stated_or_half_unit(r))
    r = pick(QC, column=st["qc"])
    coef["delta1"] = (num(r["value"]), stated_or_half_unit(r))
    r = pick(QC, column="")
    coef["B50"] = (num(r["value"]), stated_or_half_unit(r))
    return pts, coef


def c81_factor():
    return mp.mpf(427) / 192 - mp.log(2)


def reconstruct(pts, coef, alpha, eh):
    """Equations R1-R4 (section 3) and the point uncertainty u_i (section 4)."""
    a20, a40, a51, a50, a61, a60 = (coef[k][0] for k in ("a20", "a40", "a51", "a50", "a61", "a60"))
    c72, c71 = coef["c1(7,2)"][0], coef["c1(7,1)"][0]
    c81 = c81_factor() * coef["delta1"][0]
    rows = []
    for p in pts:
        x = p["z"] * alpha
        L = mp.log(1 / x**2)
        eps = p["e2ph"] / eh                                       # R1, a.u.
        g2ph = (eps - a20 - x**2 * a40) / x**3                     # R1 (YPP22a eq1)
        g2el = p["se"] + p["vp"] + g2ph                            # R2 (eq3)
        g7p = (g2el - a51 * L - a50 - alpha * a61 * L - x * a60) / x**2   # R3 (eq4)
        gnlog = g7p - c72 * L**2 - c71 * L - c81 * x * L           # R4 (YPP23 eq:ma7nlog)
        parts = ((p["u_se"]) / x**2, p["h_vp"] / x**2, p["u_2ph"] / (eh * x**5))
        rows.append(dict(z=p["z"], x=x, L=L, g2ph=g2ph, g2el=g2el, g7p=g7p, gnlog=gnlog,
                         u_parts=list(parts), u=sum(parts)))
    return rows, c81


# ---------------------------------------------------------------------------------------------
# Section 5: fits


def logL(x):
    return mp.log(1 / x**2)


BASIS = {
    "F1": [lambda x: mp.mpf(1), lambda x: x],
    "F2": [lambda x: mp.mpf(1), lambda x: x, lambda x: x**2],
    "F3": [lambda x: mp.mpf(1), lambda x: x, lambda x: x**2, lambda x: x**3],
    "F4": [lambda x: mp.mpf(1), lambda x: x, lambda x: x**2, lambda x: x**3, lambda x: x**4],
    "G1": [lambda x: mp.mpf(1), lambda x: x, lambda x: x**2 * logL(x)],
    "G2": [lambda x: mp.mpf(1), lambda x: x, lambda x: x**2 * logL(x) ** 2],
}
X2_BASIS = [logL, lambda x: mp.mpf(1), lambda x: x]  # X2: bL L + b0 + b1 x; index 0 is bL


def wls(xs, ys, us, funcs):
    """Weighted (1/u_i^2) linear least squares. Returns the parameters b, the weight rows C with
    b_k = sum_i C[k][i] y_i (C depends only on x_i and u_i), and chi^2 (section 5.4)."""
    n, m = len(xs), len(funcs)
    A = mp.matrix(n, m)
    for i, x in enumerate(xs):
        for k, f in enumerate(funcs):
            A[i, k] = f(x) / us[i]
    Minv = (A.T * A) ** -1
    C = [[sum(Minv[k, j] * A[i, j] for j in range(m)) / us[i] for i in range(n)] for k in range(m)]
    b = [sum(C[k][i] * ys[i] for i in range(n)) for k in range(m)]
    chi2 = sum(((ys[i] - sum(b[k] * funcs[k](xs[i]) for k in range(m))) / us[i]) ** 2 for i in range(n))
    return b, C, chi2


def coefficient_shapes(x):
    """dy/dp_k at x for y = G_nlog (section 5.4)."""
    L = logL(x)
    return {"a20": -1 / x**5, "a40": -1 / x**3, "a51": -L / x**2, "a50": -1 / x**2, "a60": -1 / x,
            "c1(7,2)": -(L**2), "c1(7,1)": -L, "delta1": -c81_factor() * x * L}


def fit_variant(rows, coef, rng, form):
    sel = [r for r in rows if r["z"] <= RANGES[rng]]
    xs, ys, us = [r["x"] for r in sel], [r["gnlog"] for r in sel], [r["u"] for r in sel]
    funcs = BASIS[form]
    b, C, chi2 = wls(xs, ys, us, funcs)
    c = C[0]
    shapes = [coefficient_shapes(x) for x in xs]
    per_coef = {k: abs(sum(ci * sh[k] for ci, sh in zip(c, shapes))) * coef[k][1] for k in COEFS}
    return dict(range=rng, form=form, n=len(sel), dof=len(sel) - len(funcs), b=b, b0=b[0], c=c,
                u_data=sum(abs(ci) * ui for ci, ui in zip(c, us)),
                sigma=mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c, us))),
                u_coef=sum(per_coef.values()), per_coef=per_coef, chi2=chi2,
                sum_abs_c=sum(abs(ci) for ci in c))


def variants():
    """Every (range, form) with at least one degree of freedom (X3: 18 per state)."""
    out = []
    for rng, zmax in RANGES.items():
        n = sum(1 for z in Z_ALL if z <= zmax)
        for form in FORMS:
            if n - len(BASIS[form]) >= 1:
                out.append((rng, form))
    return out


def target(coef, sp):
    """Section 6.1: T = c1(7,0) - (B50/pi^2)(1 + delta_l0/8); u_T = u(c1(7,0)) + h(B50)(...)/pi^2."""
    c70, u70 = coef["c1(7,0)"]
    b50, hb50 = coef["B50"]
    f = 1 + (mp.mpf(1) / 8 if sp == "S" else 0)
    two_loop = b50 / mp.pi**2 * f
    return c70, two_loop, c70 - two_loop, u70 + hb50 * f / mp.pi**2


# ---------------------------------------------------------------------------------------------
# Section 6: decision rule


def verdict(d, u):
    if abs(d) <= u:
        return "agree"
    if abs(d) > 3 * u:
        return "disagree"
    return "in between"


def gap_test(d, u, dstar, udstar):
    dist, s = abs(d - dstar), u + udstar
    if dist <= s:
        return "gap-compatible"
    if dist > 3 * s:
        return "gap-excluded"
    return "gap-undetermined"


def outcome(v, g):
    """Section 6.5 table: exactly one outcome for each of the nine combinations."""
    if v == "disagree":
        return "O1" if g == "gap-compatible" else "O2"
    if v == "in between":
        return "O3" if g == "gap-compatible" else "O4"
    return "O5" if g == "gap-excluded" else "O6"


OUTCOME_TEXT = {
    "O1": "the 1/Z^1 part is implicated (ranking a, b, c)",
    "O2": "a 1/Z^1 problem, not shown to be of the gap's size (ranking a and b tied, then c)",
    "O3": "a hint at the 1/Z^1 part, no claim (ranking a, b, c)",
    "O4": "unresolved (ranking b, a, c, the default)",
    "O5": "the 1/Z^1 part is ruled out as the whole cause (ranking b, c, a)",
    "O6": "the test cannot tell (ranking b, a, c, the default)",
}


def classify(per_state, extra_u=None):
    """Per-state verdicts and gap tests, joint statement (section 6.4) and outcome (6.5).
    extra_u: optional {state: added U} for the Wichmann-Kroll sensitivity check (section 2.1)."""
    out = {}
    for s, r in per_state.items():
        U = r["U"] + (extra_u[s] if extra_u else 0)
        out[s] = dict(U=U, verdict=verdict(r["D"], U), gap=gap_test(r["D"], U, r["dstar"], r["udstar"]))
    states = list(per_state)
    d_bar = sum(per_state[s]["D"] for s in states) / 3
    u_bar = sum(out[s]["U"] for s in states) / 3
    ds_bar = sum(per_state[s]["dstar"] for s in states) / 3
    uds_bar = sum(per_state[s]["udstar"] for s in states) / 3
    v, g = verdict(d_bar, u_bar), gap_test(d_bar, u_bar, ds_bar, uds_bar)
    signs = {mp.sign(per_state[s]["D"]) for s in states}
    out["joint"] = dict(D=d_bar, U=u_bar, dstar=ds_bar, udstar=uds_bar, verdict=v, gap=g,
                        outcome=outcome(v, g), same_sign=(len(signs) == 1))
    return out


def admissible(res, quadrature=False):
    """Section 5.3 rule: U_min = u_data + u_coef + u_T <= |D*_s|/2 for every state (with the
    quadrature u_data for X1). Uses no data values."""
    keep = []
    for key in variants():
        ok = True
        for s in STATES:
            f = res[s]["fits"][key]
            u_min = (f["sigma"] if quadrature else f["u_data"]) + f["u_coef"] + res[s]["uT"]
            ok = ok and u_min <= abs(res[s]["dstar"]) / 2
        if ok:
            keep.append(key)
    return keep


def primary(res, V, quadrature=False):
    """Section 5.4 for the primary fit A-F2: u_data, u_coef, u_model, u_T, U and D."""
    Vp = list(V) + [k for k in (("A", "F1"), ("A", "F2")) if k not in V]
    out = {}
    for s in STATES:
        fits = res[s]["fits"]
        f2, f1 = fits[PRIMARY], fits[("A", "F1")]
        b0s = [fits[k]["b0"] for k in Vp]
        u_data = f2["sigma"] if quadrature else f2["u_data"]
        u_model = max(2 * abs(f2["b0"] - f1["b0"]), max(b0s) - min(b0s))
        U = u_data + f2["u_coef"] + u_model + res[s]["uT"]
        out[s] = dict(b0=f2["b0"], u_data=u_data, u_coef=f2["u_coef"], u_model=u_model,
                      u_model_twice_F2_F1=2 * abs(f2["b0"] - f1["b0"]),
                      u_model_spread=max(b0s) - min(b0s), uT=res[s]["uT"], U=U,
                      T=res[s]["T"], D=f2["b0"] - res[s]["T"],
                      dstar=res[s]["dstar"], udstar=res[s]["udstar"])
    return out, Vp


def analyse(dps, alpha_label="CODATA 2018", coulomb_z20=False):
    """Sections 3 to 6 (and the inputs of X1-X3, X5) at `dps` significant digits."""
    with mp.workdps(dps):
        alpha = 1 / mp.mpf(ALPHA_INV[alpha_label])
        eh = mp.mpf(E_H_EV)
        res = {}
        for s, st in STATES.items():
            pts, coef = inputs(s, coulomb_z20)
            rows, c81 = reconstruct(pts, coef, alpha, eh)
            fits = {key: fit_variant(rows, coef, *key) for key in variants()}
            c70, two_loop, T, uT = target(coef, st["sp"])
            dstar, udstar = d_star(st["sp"])
            # X2: free single logarithm over range A, y' = G_nlog + c1(7,1) L.
            xs, us = [r["x"] for r in rows], [r["u"] for r in rows]
            yp = [r["gnlog"] + coef["c1(7,1)"][0] * r["L"] for r in rows]
            b, C, chi2 = wls(xs, yp, us, X2_BASIS)
            bl_u = sum(abs(ci) * ui for ci, ui in zip(C[0], us))
            bl_sigma = mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(C[0], us)))
            c71, u71 = coef["c1(7,1)"]
            x2 = dict(bL=b[0], u_data=bl_u, sigma=bl_sigma, diff=b[0] - c71, c71=c71, u_c71=u71,
                      consistent=abs(b[0] - c71) <= bl_u + u71, chi2=chi2)  # chi2: not in the plan
            res[s] = dict(rows=rows, coef=coef, c81=c81, fits=fits, c70=c70, two_loop=two_loop,
                          T=T, uT=uT, dstar=dstar, udstar=udstar, x2=x2)
        V = admissible(res)
        prim, Vp = primary(res, V)
        cls = classify(prim)
        # Section 2.1: Wichmann-Kroll worst case, each U_s larger by sum_i |c_i| * bound / x_40^2.
        wk_g = mp.mpf(WK_BOUND_VPSCR_Z40) / (40 * alpha) ** 2
        wk = {s: res[s]["fits"][PRIMARY]["sum_abs_c"] * wk_g for s in STATES}
        cls_wk = classify(prim, extra_u=wk)
        # X1: u_data in quadrature, V recomputed by the same rule.
        V1 = admissible(res, quadrature=True)
        prim1, Vp1 = primary(res, V1, quadrature=True)
        cls1 = classify(prim1)
        return dict(dps=dps, alpha_label=alpha_label, coulomb_z20=coulomb_z20, res=res, V=V, Vp=Vp,
                    primary=prim, cls=cls, wk_g=wk_g, wk=wk, cls_wk=cls_wk,
                    V1=V1, Vp1=Vp1, primary1=prim1, cls1=cls1)


# ---------------------------------------------------------------------------------------------
# X7: target check from YPP23 Table 2 alone


def x7(dps):
    with mp.workdps(dps):
        out = {}
        for s, st in STATES.items():
            col = st["prefix"] + " E(7,0)/Z^6"
            c0 = num(pick(T23, row="c_0", column=col)["value"])
            c1r = pick(T23, row="c_1", column=col)
            c1, u1 = num(c1r["value"]), num(c1r["uncertainty"])
            zs = list(range(2, st["zmax7"] + 1))
            ys, us = [], []
            for z in zs:
                r = pick(T23, row=f"Z = {z}", column=col)
                ys.append(z * (num(r["value"]) - c0))
                us.append(z * num(r["uncertainty"]))
            fits = {}
            for K in (2, 3, 4):
                funcs = [lambda Z: mp.mpf(1)] + [(lambda k: (lambda Z: mp.mpf(Z) ** (-k)))(k) for k in range(1, K + 1)]
                b, C, chi2 = wls(zs, ys, us, funcs)
                ud = sum(abs(ci) * ui for ci, ui in zip(C[0], us))
                fits[K] = dict(c1=b[0], u_data=ud, chi2=chi2, dof=len(zs) - len(funcs),
                               overlaps=abs(b[0] - c1) <= ud + u1)
            vals = [fits[K]["c1"] for K in fits]
            out[s] = dict(zs=zs, c1_printed=c1, u_c1_printed=u1, fits=fits, spread=max(vals) - min(vals))
        return out


# ---------------------------------------------------------------------------------------------
# Gates I1 to I5 (section 2.4)


def gate_i1():
    """S6 passed: the comparison script reports 0 differences and no lead value outside the
    checker's files (so YPP23 Table 2's c_1 row and the quoted constants were compared too)."""
    p = subprocess.run([sys.executable, "-I", str(COMPARE)], capture_output=True, text=True, cwd=ROOT)
    out = p.stdout
    diffs0 = "differences: 0" in out
    lead_only0 = "lead only (not in the checker's files): 0" in out
    # Every lead value was compared, so these were too: the c_1 row and the 3 quoted constants.
    covered = sum(r["row"] == "c_1" for r in RAW[T23]) == 8 and len(RAW[QC]) == 3
    ok = p.returncode == 0 and diffs0 and lead_only0 and covered
    first = out.strip().splitlines()[:2]
    return ok, f"compare_hb_transcriptions.py exit {p.returncode}; " + "; ".join(first) + \
        f"; lead only 0: {lead_only0} (so the c_1 row and the 3 quoted constants were compared)"


def gate_i2_i3_i4(dps=DPS_MAIN):
    with mp.workdps(dps):
        lines, ok2, ok3, ok4 = [], True, True, True
        for s, st in STATES.items():
            a72 = pick(T5, row=st["row5"], column="a72")
            c72 = pick(T23, row="c_1", column=st["c72col"])
            same = num(a72["value"]) == num(c72["value"]) and a72["printed"].replace(" ", "") == c72["printed"].replace(" ", "")
            d1 = num(pick(QC, column=st["qc"])["value"])
            dev = abs(-d1 / mp.pi - num(c72["value"]))
            ok2 = ok2 and same and dev <= mp.mpf("1e-6")
            lines.append(f"I2 {s}: a72 = {a72['printed']}, c1(7,2) = {c72['printed']} (equal as printed: {same}); "
                         f"|-delta1/pi - c1(7,2)| = {mp.nstr(dev, 3)} (<= 1e-6: {dev <= mp.mpf('1e-6')})")
            a71 = num(pick(T5, row=st["row5"], column="a71")["value"])
            c71r = pick(T23, row="c_1", column=st["prefix"] + " E(7,1)/Z^6")
            lim = mp.mpf("0.00005") + num(c71r["uncertainty"])
            dev3 = abs(a71 - num(c71r["value"]))
            ok3 = ok3 and dev3 <= lim
            lines.append(f"I3 {s}: |a71 - c1(7,1)| = {mp.nstr(dev3, 3)} <= {mp.nstr(lim, 3)}: {dev3 <= lim}")
            for f, label in ((T1, "G_sescr"), (T3, "dE_2ph")):
                fe = pick(f, row="Z = 20", variant="", column=st["col"])
                co = pick(f, row="Z = 20", variant="Coulomb gauge", column=st["col"])
                d = abs(num(fe["value"]) - num(co["value"]))
                lim4 = num(fe["uncertainty"]) + num(co["uncertainty"])
                ok4 = ok4 and d <= lim4
                lines.append(f"I4 {s} {label} at Z = 20: Feynman {fe['printed']}, Coulomb {co['printed']}; "
                             f"|difference| = {mp.nstr(d, 3)} <= {mp.nstr(lim4, 3)}: {d <= lim4}")
        return ok2, ok3, ok4, lines


def flatten(obj, path=""):
    """Every mpf (and every string or bool classification) in a nested result, by path."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from flatten(v, f"{path}/{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            yield from flatten(v, f"{path}[{i}]")
    elif isinstance(obj, (mp.mpf, str, bool, int)):
        yield path, obj


def gate_i5(r50, r80):
    """|q - q'| <= 1e-20 max(1, |q'|) for every number, and identical classifications."""
    a, b = dict(flatten(r50)), dict(flatten(r80))
    worst, worst_path, n_num, mismatched = mp.mpf(0), None, 0, []
    with mp.workdps(DPS_CHECK):
        for k, q2 in b.items():
            q = a.get(k)
            if isinstance(q2, mp.mpf):
                n_num += 1
                rel = abs(mp.mpf(q) - q2) / max(1, abs(q2))
                if rel > worst:
                    worst, worst_path = rel, k
            elif k not in ("/dps",) and q != q2:
                mismatched.append(k)
    ok = worst <= mp.mpf("1e-20") and not mismatched and set(a) == set(b)
    return ok, n_num, worst, worst_path, mismatched


# ---------------------------------------------------------------------------------------------
# Design re-run (section 5.3): a3_design.py on the S6-checked files, and this script's U_min


def design_rerun():
    """Section 5.3, run before any fit: re-run a3_design.py on the S6-checked files, check that its
    output equals the committed a3_design_output.txt, and take its admissible set V. Uses no data
    values. Returns (same_output, {state: a3_design.design(state)}, V_design)."""
    p = subprocess.run([sys.executable, "-I", str(DESIGN)], capture_output=True, text=True, cwd=ROOT)
    same_output = p.returncode == 0 and p.stdout == DESIGN_OUTPUT.read_text()
    import importlib.util
    spec = importlib.util.spec_from_file_location("a3_design", DESIGN)
    saved = mp.mp.dps
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)  # sets mp.mp.dps = 50 on import
    with mp.workdps(50):
        design = {s: mod.design(s) for s in STATES}
        V_design = [(k[0].split(" ")[0], k[1].split(":")[0]) for k in mod.admissible_set(design)]
    mp.mp.dps = saved
    return same_output, design, V_design


def design_weights_check(r50, design):
    """After the fits: this script's own weights must give a3_design's u_data, sigma, u_coef and
    U_min for every variant. Returns the largest absolute difference."""
    names = {"A": "A (Z 10-40, 12 points)", "B": "B (Z 10-30, 9 points)", "C": "C (Z 10-20, 6 points)"}
    worst = mp.mpf(0)
    with mp.workdps(50):
        for s in STATES:
            _, results, _, _, _ = design[s]
            for (rng, form), f in r50["res"][s]["fits"].items():
                d = next(r for r in results if r["range"] == names[rng] and r["d"].startswith(form + ":"))
                for mine, theirs in ((f["u_data"], d["u_data"]), (f["sigma"], d["sigma"]),
                                     (f["u_coef"], d["u_coef"]), (f["u_data"] + f["u_coef"] + r50["res"][s]["uT"], d["u_min"])):
                    worst = max(worst, abs(mine - theirs))
    return worst


# ---------------------------------------------------------------------------------------------
# Report


def f(v, n=4):
    return mp.nstr(v, n, min_fixed=-4, max_fixed=4)


def vname(key):
    return f"{key[0]}-{key[1]}"


FIT_BLUE, TARGET_ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#222222", "#555555", "#d9d9d9"


def svg_figure(r50, path):
    """G_nlog against Z with the primary fit, b0 +- U and T_s (for reading only, section 9).
    Colours: categorical slots 1 and 2 of the dataviz reference palette (validated, light mode);
    text stays in ink colours; every point carries a <title> tooltip; the table view is the output
    file. Returns the list of plotted (x, y) pixel positions for the geometry check in the tests."""
    W, H, ml, mr, mt, mb, legend_h = 330, 268, 64, 14, 30, 44, 28
    placed = []
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{3 * W}" height="{H + legend_h}" '
             f'font-family="sans-serif" font-size="11" role="img">',
             "<title>R2 (exploratory): G_nlog against Z, primary fit A-F2, extrapolated value and target</title>",
             "<desc>For reading only. All values are in helium/allorder-crosscheck/analysis/r2_analysis_output.txt.</desc>",
             f'<rect width="{3 * W}" height="{H + legend_h}" fill="white"/>']
    for j, s in enumerate(STATES):
        res = r50["res"][s]
        rows, fit, T = res["rows"], res["fits"][PRIMARY], res["T"]
        pr = r50["primary"][s]
        ys = [float(r["gnlog"]) for r in rows]
        lo = min([y - float(r["u"]) for y, r in zip(ys, rows)] + [float(T - pr["U"]), float(fit["b0"] - pr["U"])])
        hi = max([y + float(r["u"]) for y, r in zip(ys, rows)] + [float(T + pr["U"]), float(fit["b0"] + pr["U"])])
        pad = 0.06 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        x0 = j * W
        left, right, top, bottom = x0 + ml, x0 + W - mr, mt, H - mb

        def X(z):  # horizontal position of nuclear charge z (one axis, in Z; the fits use x = Z alpha)
            return left + (z / 42) * (right - left)

        def Y(y):
            return top + (hi - y) / (hi - lo) * (bottom - top)
        name = s.replace("^3", "\u00b3").replace("_0", "\u2080").replace("_1", "\u2081").replace("_2", "\u2082")
        parts.append(f'<clipPath id="clip{j}"><rect x="{left}" y="{top}" width="{right - left}" height="{bottom - top}"/></clipPath>')
        parts.append(f'<text x="{left}" y="{top - 12}" font-weight="bold" fill="{INK}">{name}</text>')
        for k in range(5):  # recessive horizontal grid with labels
            yv = lo + (hi - lo) * k / 4
            parts.append(f'<line x1="{left}" y1="{Y(yv):.1f}" x2="{right}" y2="{Y(yv):.1f}" stroke="{GRID}" stroke-width="1"/>')
            parts.append(f'<text x="{left - 5}" y="{Y(yv) + 4:.1f}" text-anchor="end" fill="{INK2}">{yv:.2f}</text>')
        parts.append(f'<line x1="{left}" y1="{bottom}" x2="{right}" y2="{bottom}" stroke="{INK2}"/>')
        for t in (0, 10, 20, 30, 40):
            parts.append(f'<line x1="{X(t):.1f}" y1="{bottom}" x2="{X(t):.1f}" y2="{bottom + 4}" stroke="{INK2}"/>')
            parts.append(f'<text x="{X(t):.1f}" y="{bottom + 16}" text-anchor="middle" fill="{INK2}">{t}</text>')
        parts.append(f'<text x="{(left + right) / 2:.1f}" y="{bottom + 32}" text-anchor="middle" fill="{INK2}">Z (the fits use x = Z\u03b1)</text>')
        parts.append(f'<text x="{x0 + 14}" y="{(top + bottom) / 2:.1f}" text-anchor="middle" fill="{INK2}" '
                     f'transform="rotate(-90 {x0 + 14} {(top + bottom) / 2:.1f})">G_nlog [m\u03b1\u00b2(Z\u03b1)\u2075]</text>')
        # Primary fit A-F2, drawn from Z = 0 to 42 (2 px line, clipped to the plot area).
        b = [float(v) for v in fit["b"]]
        a = 1 / float(ALPHA_INV["CODATA 2018"])
        pts = " ".join(f"{X(z):.1f},{Y(b[0] + b[1] * (z * a) + b[2] * (z * a) ** 2):.1f}" for z in [i * 42 / 84 for i in range(85)])
        parts.append(f'<polyline points="{pts}" fill="none" stroke="{FIT_BLUE}" stroke-width="2" clip-path="url(#clip{j})"/>')
        # Data with error bars (neutral ink; 8 px markers with a 2 px white ring).
        for r, y in zip(rows, ys):
            zv, u = r["z"], float(r["u"])
            parts.append(f'<g><title>Z = {zv}: G_nlog = {y:.4f} \u00b1 {u:.4f}</title>'
                         f'<line x1="{X(zv):.1f}" y1="{Y(y - u):.1f}" x2="{X(zv):.1f}" y2="{Y(y + u):.1f}" stroke="{INK}" stroke-width="1.5"/>'
                         f'<circle cx="{X(zv):.1f}" cy="{Y(y):.1f}" r="4" fill="{INK}" stroke="white" stroke-width="2"/></g>')
            placed.append((X(zv), Y(y - u), Y(y + u)))
        # Extrapolated b0 +- U and the target T +- u_T at Z = 0, side by side.
        b0, U, uT = float(fit["b0"]), float(pr["U"]), float(pr["uT"])
        xb, xt = X(0) + 5, X(0) + 17
        parts.append(f'<g><title>A-F2 at Z = 0: b0 = {b0:.4f} \u00b1 U = {U:.3f}</title>'
                     f'<line x1="{xb:.1f}" y1="{Y(b0 - U):.1f}" x2="{xb:.1f}" y2="{Y(b0 + U):.1f}" stroke="{FIT_BLUE}" stroke-width="2"/>'
                     f'<circle cx="{xb:.1f}" cy="{Y(b0):.1f}" r="4.5" fill="{FIT_BLUE}" stroke="white" stroke-width="2"/></g>')
        parts.append(f'<g><title>Target T = {float(T):.6f} \u00b1 {uT:.4f}</title>'
                     f'<rect x="{xt - 4.5:.1f}" y="{Y(float(T)) - 4.5:.1f}" width="9" height="9" fill="{TARGET_ORANGE}" stroke="white" stroke-width="2"/></g>')
        parts.append(f'<text x="{xt + 9:.1f}" y="{Y(float(T)) + 4:.1f}" fill="{INK}">T</text>')
        # Annotation in the empty lower-left corner (the data fall from upper left to lower right).
        parts.append(f'<text x="{left + 30}" y="{bottom - 8}" fill="{INK2}">D = {float(pr["D"]):.3f}, U = {U:.3f}</text>')
        placed.extend([(xb, Y(b0 - U), Y(b0 + U)), (xt, Y(float(T)), Y(float(T)))])
    # One legend row for the whole figure.
    ly = H + legend_h / 2
    parts.append(f'<circle cx="74" cy="{ly:.1f}" r="4" fill="{INK}"/>'
                 f'<text x="84" y="{ly + 4:.1f}" fill="{INK}">YPP22a all-order data, G_nlog \u00b1 u_i</text>'
                 f'<line x1="330" y1="{ly:.1f}" x2="350" y2="{ly:.1f}" stroke="{FIT_BLUE}" stroke-width="2"/>'
                 f'<circle cx="340" cy="{ly:.1f}" r="4" fill="{FIT_BLUE}"/>'
                 f'<text x="358" y="{ly + 4:.1f}" fill="{INK}">primary fit A-F2 and its value at Z = 0 (\u00b1 U)</text>'
                 f'<rect x="665.5" y="{ly - 4.5:.1f}" width="9" height="9" fill="{TARGET_ORANGE}"/>'
                 f'<text x="680" y="{ly + 4:.1f}" fill="{INK}">target T (YPP23 \u03b1 expansion)</text>')
    parts.append("</svg>")
    path.write_text("\n".join(parts) + "\n")
    return dict(width=3 * W, height=H + legend_h, plot_top=mt, plot_bottom=H - mb, placed=placed)


def to_json(r, x7r):
    def s(v):
        return mp.nstr(v, 25) if isinstance(v, mp.mpf) else v
    out = dict(plan_commit=PLAN_COMMIT, dps=r["dps"], label="exploratory (DEVIATIONS.md D-001)",
               V=[vname(k) for k in r["V"]], V_X1=[vname(k) for k in r["V1"]], states={})
    for st in STATES:
        res, pr, c = r["res"][st], r["primary"][st], r["cls"][st]
        out["states"][st] = dict(
            T=s(res["T"]), u_T=s(res["uT"]), c1_70=s(res["c70"]), c1_70_2loop=s(res["two_loop"]),
            D_star=s(res["dstar"]), u_D_star=s(res["udstar"]),
            points=[dict(Z=p["z"], x=s(p["x"]), G_2ph=s(p["g2ph"]), G_2elQED=s(p["g2el"]), G_7plus=s(p["g7p"]),
                         G_nlog=s(p["gnlog"]), u=s(p["u"])) for p in res["rows"]],
            fits={vname(k): dict(b0=s(v["b0"]), u_data=s(v["u_data"]), sigma=s(v["sigma"]), u_coef=s(v["u_coef"]),
                                 chi2=s(v["chi2"]), dof=v["dof"]) for k, v in res["fits"].items()},
            primary=dict(b0=s(pr["b0"]), u_data=s(pr["u_data"]), u_coef=s(pr["u_coef"]), u_model=s(pr["u_model"]),
                         u_T=s(pr["uT"]), U=s(pr["U"]), D=s(pr["D"]), verdict=c["verdict"], gap=c["gap"]),
            X1=dict(U=s(r["primary1"][st]["U"]), D=s(r["primary1"][st]["D"]), u_model=s(r["primary1"][st]["u_model"]),
                    verdict=r["cls1"][st]["verdict"], gap=r["cls1"][st]["gap"]),
            X2={k: s(v) for k, v in res["x2"].items()},
            X7={str(K): {k: s(v) for k, v in fx.items()} for K, fx in x7r[st]["fits"].items()},
            WK_worst_case=s(r["wk"][st]))
    j, j1 = r["cls"]["joint"], r["cls1"]["joint"]
    out["joint"] = {k: s(v) for k, v in j.items()}
    out["joint_X1"] = {k: s(v) for k, v in j1.items()}
    return out


def main(outdir=HERE):
    outdir = pathlib.Path(outdir)
    mp.mp.dps = DPS_MAIN  # section 2.3: every quantity at 50 digits, also those computed in main()
    print("# R2: H-B all-order cross-check (exploratory; run before registration under DEVIATIONS.md D-001)")
    print()
    print(f"Plan: helium/approaches/A3_hb_analysis_plan.md as committed in {PLAN_COMMIT}. Inputs: the S5 CSV files")
    print("(blind-checked in S6). Constants: alpha^-1 = 137.035999084 (CODATA 2018), E_h = 27.211386245988 eV.")
    print("Units: G_2ph, G_2elQED in m alpha^2 (Z alpha)^3; G^(7+), G_nlog, b0, D and every u, U in m alpha^2 (Z alpha)^5.")
    print("All numbers are estimates (PREREGISTRATION.md section 2), propagated linearly; nothing here is certified.")
    print()

    # Gates I1-I4 before any G is computed.
    print("## Gates (section 2.4)")
    print()
    ok1, msg1 = gate_i1()
    print(f"- I1 (S6 passed): {'PASS' if ok1 else 'FAIL'}. {msg1}")
    ok2, ok3, ok4, lines = gate_i2_i3_i4()
    print(f"- I2 (double logarithm): {'PASS' if ok2 else 'FAIL'}")
    print(f"- I3 (single logarithm): {'PASS' if ok3 else 'FAIL'}")
    print(f"- I4 (gauge at Z = 20): {'PASS' if ok4 else 'FAIL'}")
    for ln in lines:
        print(f"  - {ln}")
    if not (ok1 and ok2 and ok3 and ok4):
        print()
        print("A gate failed: R2 stops here, before computing G_nlog (section 2.4).")
        return 1

    # Section 5.3: re-run the design calculation before any fit (it uses no data values).
    same_output, design, V_design = design_rerun()
    r50 = analyse(DPS_MAIN)
    r80 = analyse(DPS_CHECK)
    x7_50, x7_80 = x7(DPS_MAIN), x7(DPS_CHECK)
    sec36 = lambda r: dict(res={s: dict(rows=r["res"][s]["rows"], fits={vname(k): v for k, v in r["res"][s]["fits"].items()},
                                        T=r["res"][s]["T"], uT=r["res"][s]["uT"]) for s in STATES},
                           V=[vname(k) for k in r["V"]], primary=r["primary"], cls=r["cls"], cls_wk=r["cls_wk"])
    ok5, n5, worst5, path5, mism5 = gate_i5(sec36(r50), sec36(r80))
    secondary = lambda r, x: dict(x2={s: r["res"][s]["x2"] for s in STATES}, primary1=r["primary1"], cls1=r["cls1"], x7=x)
    okx, nx, worstx, _, mismx = gate_i5(secondary(r50, x7_50), secondary(r80, x7_80))
    print(f"- I5 (50 vs 80 digits, sections 3 to 6): {'PASS' if ok5 else 'FAIL'}. {n5} numbers compared; "
          f"largest |q - q'|/max(1,|q'|) = {mp.nstr(worst5, 3)} (at {path5}); classifications identical: {not mism5}")
    print(f"  - also for X1, X2 and X7 (not part of the gate): {nx} numbers, largest {mp.nstr(worstx, 3)}; "
          f"classifications identical: {not mismx}")
    if not ok5:
        print()
        print("Gate I5 failed: R2 stops here; a human decides (section 2.4).")
        return 1

    # Section 5.3: V by the rule, and the design re-run.
    worst_d = design_weights_check(r50, design)
    print()
    print("## Admissible set and design re-run (section 5.3)")
    print()
    print(f"- a3_design.py re-run on the S6-checked files, before any fit: output identical to the committed a3_design_output.txt: {same_output}")
    print(f"- this script's u_data, sigma, u_coef and U_min for all 54 variants agree with a3_design.design() to {mp.nstr(worst_d, 3)}")
    print(f"- V by the rule (this script): {', '.join(vname(k) for k in r50['V'])}; a3_design.admissible_set: "
          f"{', '.join(vname(k) for k in V_design)}; the plan's V = A-F1, A-F2, A-G2, B-F1: "
          f"{[vname(k) for k in r50['V']] == ['A-F1', 'A-F2', 'A-G2', 'B-F1']}")
    print(f"- u_model runs over V' = V U {{A-F1, A-F2}} = {', '.join(vname(k) for k in r50['Vp'])}")

    # Per-point tables (section 9).
    print()
    print("## Reconstruction, per state (sections 3 and 4)")
    for s in STATES:
        res = r50["res"][s]
        print()
        print(f"### {s}")
        print()
        print(f"c1(8,1) = (427/192 - ln 2) delta1 = {f(res['c81'], 8)}")
        print()
        print("| Z | x = Z alpha | G_2ph | G_2elQED | G^(7+) | G_nlog | u_i |")
        print("|---|---|---|---|---|---|---|")
        for p in res["rows"]:
            print(f"| {p['z']} | {f(p['x'], 6)} | {f(p['g2ph'], 8)} | {f(p['g2el'], 8)} | {f(p['g7p'], 7)} | "
                  f"{f(p['gnlog'], 7)} | {f(p['u'], 3)} |")

    # X3 table.
    print()
    print("## X3: every fit form on every range (b0 is the extrapolated G_nlog(0))")
    for s in STATES:
        res = r50["res"][s]
        print()
        print(f"### {s} (T = {f(res['T'], 7)})")
        print()
        print("| Variant | points | dof | b0 | u_data (linear) | u_data (quadrature) | u_coef | chi^2 | in V |")
        print("|---|---|---|---|---|---|---|---|---|")
        for key, v in res["fits"].items():
            print(f"| {vname(key)} | {v['n']} | {v['dof']} | {f(v['b0'], 6)} | {f(v['u_data'], 3)} | {f(v['sigma'], 3)} | "
                  f"{f(v['u_coef'], 3)} | {f(v['chi2'], 4)} | {'yes' if key in r50['V'] else ''} |")

    # Primary result.
    print()
    print("## Primary result: fit A-F2 (sections 5.4 and 6)")
    print()
    print("| State | b0 = G_nlog(0) | T | D = b0 - T | u_data | u_coef | u_model | u_T | U | abs(D)/U | verdict | D* | u(D*) | gap test |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in STATES:
        pr, c = r50["primary"][s], r50["cls"][s]
        print(f"| {s} | {f(pr['b0'], 6)} | {f(pr['T'], 7)} | {f(pr['D'], 4)} | {f(pr['u_data'], 3)} | {f(pr['u_coef'], 3)} | "
              f"{f(pr['u_model'], 3)} | {f(pr['uT'], 2)} | {f(pr['U'], 3)} | {f(abs(pr['D']) / pr['U'], 3)} | {c['verdict']} | "
              f"{f(pr['dstar'], 4)} | {f(pr['udstar'], 2)} | {c['gap']} |")
    print()
    for s in STATES:
        pr = r50["primary"][s]
        print(f"- {s}: u_model = max(2|b0(A-F2) - b0(A-F1)| = {f(pr['u_model_twice_F2_F1'], 3)}, "
              f"spread over V' = {f(pr['u_model_spread'], 3)}) = {f(pr['u_model'], 3)}")
    j = r50["cls"]["joint"]
    print()
    print("Joint statement (section 6.4):")
    print(f"- D_bar = {f(j['D'], 4)}, U_bar = {f(j['U'], 3)}, |D_bar|/U_bar = {f(abs(j['D']) / j['U'], 3)}; "
          f"D_bar* = {f(j['dstar'], 4)}, u_bar* = {f(j['udstar'], 2)}")
    print(f"- joint verdict: {j['verdict']}; joint gap test: {j['gap']} "
          f"(|D_bar - D_bar*| = {f(abs(j['D'] - j['dstar']), 3)} against U_bar + u_bar* = {f(j['U'] + j['udstar'], 3)})")
    print(f"- all three D_s have the same sign: {j['same_sign']}")
    print(f"- OUTCOME (section 6.5): {j['outcome']}: {OUTCOME_TEXT[j['outcome']]}")

    # Wichmann-Kroll sensitivity (section 2.1), reported only.
    print()
    print("Wichmann-Kroll worst case (section 2.1; reported only, changes no verdict):")
    print(f"- bound in G_nlog: {f(r50['wk_g'], 3)}; U_s larger by " +
          ", ".join(f"{s} {f(r50['wk'][s], 3)}" for s in STATES) + f"; U_bar by {f(sum(r50['wk'].values()) / 3, 3)}")
    changed = []
    for key in list(STATES) + ["joint"]:
        for field in ("verdict", "gap") + (("outcome",) if key == "joint" else ()):
            if r50["cls"][key][field] != r50["cls_wk"][key][field]:
                changed.append(f"{key} {field}: {r50['cls'][key][field]} -> {r50['cls_wk'][key][field]}")
    print("- classifications that would change: " + ("; ".join(changed) if changed else "none"))

    # Secondary analyses.
    print()
    print("## Secondary analyses (section 7; exploratory, never change the outcome)")
    print()
    print("### X1: u_data in quadrature")
    print()
    print(f"V(X1) by the rule: {', '.join(vname(k) for k in r50['V1'])} "
          f"(plan: A-F1, A-F2, A-G2, B-F1, B-F2, B-G2, C-F1: "
          f"{[vname(k) for k in r50['V1']] == ['A-F1', 'A-F2', 'A-G2', 'B-F1', 'B-F2', 'B-G2', 'C-F1']})")
    print()
    print("| State | D | u_data (quadrature) | u_coef | u_model | u_T | U | abs(D)/U | verdict | gap test |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for s in STATES:
        pr, c = r50["primary1"][s], r50["cls1"][s]
        print(f"| {s} | {f(pr['D'], 4)} | {f(pr['u_data'], 3)} | {f(pr['u_coef'], 3)} | {f(pr['u_model'], 3)} | "
              f"{f(pr['uT'], 2)} | {f(pr['U'], 3)} | {f(abs(pr['D']) / pr['U'], 3)} | {c['verdict']} | {c['gap']} |")
    j1 = r50["cls1"]["joint"]
    print()
    print(f"Joint (X1): D_bar = {f(j1['D'], 4)}, U_bar = {f(j1['U'], 3)}; verdict {j1['verdict']}; "
          f"gap test {j1['gap']}; outcome {j1['outcome']}: {OUTCOME_TEXT[j1['outcome']]}")
    print()
    print("### X2: free single logarithm (range A, bL L + b0 + b1 x)")
    print()
    print("| State | bL | u_data(bL) linear | quadrature | c1(7,1) | bL - c1(7,1) | consistent | chi^2 (9 dof; not in the plan) |")
    print("|---|---|---|---|---|---|---|---|")
    for s in STATES:
        x2 = r50["res"][s]["x2"]
        print(f"| {s} | {f(x2['bL'], 5)} | {f(x2['u_data'], 3)} | {f(x2['sigma'], 3)} | {f(x2['c71'], 5)}({f(x2['u_c71'], 1)}) | "
              f"{f(x2['diff'], 3)} | {'consistent' if x2['consistent'] else 'inconsistent'} | {f(x2['chi2'], 4)} |")

    # X4: CODATA 2022 alpha.
    r22 = analyse(DPS_MAIN, alpha_label="CODATA 2022")
    print()
    print("### X4: alpha^-1 = 137.035999177 (CODATA 2022)")
    print()
    print("Change of b0 (CODATA 2022 minus CODATA 2018) for every X3 variant:")
    print()
    print("| Variant | " + " | ".join(STATES) + " |")
    print("|---|" + "---|" * len(STATES))
    for k in variants():
        print(f"| {vname(k)} | " + " | ".join(f(r22['res'][s]['fits'][k]['b0'] - r50['res'][s]['fits'][k]['b0'], 3)
                                          for s in STATES) + " |")
    print()
    for s in STATES:
        db = max(abs(r22["res"][s]["fits"][k]["b0"] - r50["res"][s]["fits"][k]["b0"]) for k in variants())
        dD = r22["primary"][s]["D"] - r50["primary"][s]["D"]
        print(f"- {s}: largest |change of b0| over the 18 variants = {f(db, 3)}; change of D (primary) = {f(dD, 3)}")
    n_big = sum(1 for s in STATES for k in variants()
                if abs(r22["res"][s]["fits"][k]["b0"] - r50["res"][s]["fits"][k]["b0"]) > mp.mpf("1e-6"))
    prim_small = all(abs(r22["primary"][s]["D"] - r50["primary"][s]["D"]) < mp.mpf("1e-6") for s in STATES)
    print(f"- the plan expected changes below 1e-6: {n_big} of the 54 b0 changes exceed it; "
          f"the change of D of the primary fit is below 1e-6 for every state: {prim_small}")
    print(f"- outcome with CODATA 2022: {r22['cls']['joint']['outcome']}; V unchanged: {r22['V'] == r50['V']}")

    # X5.
    print()
    print("### X5: YPP23's description")
    print()
    ratios = {s: abs(r50["primary"][s]["D"]) / r50["primary"][s]["U"] for s in STATES}
    print(f"- the three D_s have the same sign: {'yes' if j['same_sign'] else 'no'} "
          f"(signs: {', '.join('+' if r50['primary'][s]['D'] > 0 else '-' for s in STATES)})")
    in_window = all(1 < ratios[s] <= 3 for s in STATES)
    print(f"- 1 < |D_s|/U_s <= 3 for all three states: {'yes' if in_window else 'no'} "
          f"({', '.join(f'{s} {f(ratios[s], 3)}' for s in STATES)})")

    # X6: Coulomb gauge at Z = 20.
    r6 = analyse(DPS_MAIN, coulomb_z20=True)
    print()
    print("### X6: Coulomb gauge at Z = 20")
    print()
    for s in STATES:
        b0, D = r6["primary"][s]["b0"], r6["primary"][s]["D"]
        print(f"- {s}: b0(A-F2) = {f(b0, 7)} (change {f(b0 - r50['primary'][s]['b0'], 3)}); "
              f"D = {f(D, 5)} (change {f(D - r50['primary'][s]['D'], 3)})")
    # X4 and X6 repeated at 80 digits (not part of gate I5, which covers sections 3 to 6).
    worst46 = mp.mpf(0)
    for r_50, r_80 in ((r22, analyse(DPS_CHECK, alpha_label="CODATA 2022")), (r6, analyse(DPS_CHECK, coulomb_z20=True))):
        with mp.workdps(DPS_CHECK):
            for s in STATES:
                pairs = [(r_50["res"][s]["fits"][k]["b0"], r_80["res"][s]["fits"][k]["b0"]) for k in variants()]
                pairs.append((r_50["primary"][s]["D"], r_80["primary"][s]["D"]))
                for q, q2 in pairs:
                    worst46 = max(worst46, abs(mp.mpf(q) - q2) / max(1, abs(q2)))
    print()
    print(f"X4 and X6 repeated at 80 digits: largest |q - q'|/max(1,|q'|) over every b0 and D = {mp.nstr(worst46, 3)}")

    # X7.
    print()
    print("### X7: target check from YPP23 Table 2 alone, y = Z [E(7,0)/Z^6 - c0] = c1 + sum_k d_k Z^-k")
    print()
    print("| State | Z range | K | fitted c1 | u_data (linear) | chi^2 | dof | overlaps printed c1(7,0) |")
    print("|---|---|---|---|---|---|---|---|")
    for s in STATES:
        xr = x7_50[s]
        for K, fx in xr["fits"].items():
            print(f"| {s} | {xr['zs'][0]}-{xr['zs'][-1]} | {K} | {f(fx['c1'], 6)} | {f(fx['u_data'], 3)} | "
                  f"{f(fx['chi2'], 3)} | {fx['dof']} | {'yes' if fx['overlaps'] else 'no'} |")
    print()
    for s in STATES:
        xr = x7_50[s]
        print(f"- {s}: printed c1(7,0) = {f(xr['c1_printed'], 4)}({f(xr['u_c1_printed'], 1)}); spread of the three fitted c1 = "
              f"{f(xr['spread'], 3)}")

    svg_figure(r50, outdir / "r2_gnlog.svg")
    (outdir / "r2_results.json").write_text(json.dumps(to_json(r50, x7_50), indent=1) + "\n")
    print()
    print("Figure: r2_gnlog.svg (for reading only). Numbers at 25 digits: r2_results.json.")
    return 0


if __name__ == "__main__":
    # Optional: --outdir DIR writes r2_results.json and r2_gnlog.svg there (the tests use it).
    args = sys.argv[1:]
    sys.exit(main(args[args.index("--outdir") + 1]) if "--outdir" in args else main())
