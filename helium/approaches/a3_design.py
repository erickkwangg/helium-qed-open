"""Design calculation for the H-B analysis plan (task A3): how precise can R2 be?

Setup-phase planning work (helium/TASKS.md, A3). This script does NOT run the H-B
analysis. It never reads the published all-order VALUES of YPP22a Tables 1 and 3, and it
reads Table 2's printed strings only to find the rounding unit (the number of decimals).
It computes no G_2elQED, no G_nlog, no extrapolated value and no deviation.

What it uses, and why that is allowed before the analysis:
  * The Z grid and the published UNCERTAINTIES of YPP22a Tables 1 and 3 (and the rounding
    unit of Table 2). A least-squares intercept is linear in the data, b0 = sum_i c_i y_i,
    and the weights c_i depend only on the Z grid and the uncertainties, not on the data
    values y_i. So the precision of every fit variant can be computed in advance.
  * The printed Z-alpha expansion coefficients (YPP22a Tables 4 and 5) and YPP23's
    c_1 coefficients and delta_1, only to find their rounding units or stated uncertainties.

What it prints, for 2^3S_1, 2^3P_0 and 2^3P_2 (units of the function G, m alpha^2 (Z alpha)^5):
  1. The uncertainty of each all-order point after the reconstruction of A3 section 3:
     u_i = [u(G_sescr) + u_round(G_vpscr)] / x^2 + u(dE_2ph) / (E_h x^5), with x = Z alpha.
  2. For each fit variant (polynomial degree d in x, Z range): the data uncertainty of the
     extrapolated value, u_data = sum_i |c_i| u_i (linear, as PREREGISTRATION.md section 2
     combines numerical uncertainties), the quadrature value for comparison, and the effect of
     rounding the published coefficients, u_coef (each coefficient moved by half a unit in its
     last printed digit, or by its stated uncertainty; effects added linearly).
  3. u_T, the uncertainty of the comparison target c_1^(7,0) - c_1^(7,0)(2loop).
  4. The gap-equivalent deviation D* (from A1) divided by the smallest possible total
     uncertainty U_min = u_data + u_coef + u_T. The model (truncation) uncertainty of A3
     section 5.4 can only be computed from the data, so the real U is larger than U_min.
  5. The admissible set V of plan section 5.3 (and V for secondary analysis X1), the joint
     thresholds of plan section 8, the same thresholds with the gap uncertainties added
     linearly (plan section 6.3), and a bound on the Wichmann-Kroll term that YPP22a omits
     (plan section 2.1).

Run from the repository root:  python helium/approaches/a3_design.py
Its output is committed as a3_design_output.txt and used in A3_hb_analysis_plan.md.
"""

import csv
import pathlib

import mpmath as mp

mp.mp.dps = 50

ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "helium" / "allorder-crosscheck" / "data"

# Constants fixed by the plan (A3 section 2.2).
ALPHA = 1 / mp.mpf("137.035999084")  # CODATA 2018
E_H_EV = mp.mpf("27.211386245988")  # CODATA 2018 Hartree energy in eV, as YPP22a quotes it

STATES = {
    # plan label: (YPP22a Tables 1-3 column, Tables 4-5 row, YPP23 column prefix, P or S)
    "2^3S_1": ("(1s2s)_1 = 2^3S_1", "2^3S", "2^3S", "S"),
    "2^3P_0": ("(1s2p1/2)_0 = 2^3P_0", "2^3P_0", "2^3P_0", "P"),
    "2^3P_2": ("(1s2p3/2)_2 = 2^3P_2", "2^3P_2", "2^3P_2", "P"),
}
Z_ALL = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]
RANGES = {"A (Z 10-40, 12 points)": 40, "B (Z 10-30, 9 points)": 30, "C (Z 10-20, 6 points)": 20}

# Gap-equivalent deviations, fixed from A1 (a1_gap_arithmetic_output.txt sections 6 and 7):
# 2^3S: -3.505(384) alpha^7 m / 32; 2^3P: -3.65 alpha^7 m / 32 from the 2^3P ionization
# energy, theory - experiment = -0.497(17) MHz, with 1 alpha^7 m = 0.1361544 MHz.
UNIT_MHZ = mp.mpf("0.1361544")
D_STAR = {
    "S": (-mp.mpf("3.505") / 32, mp.mpf("0.384") / 32),
    "P": (-(mp.mpf("0.497") / UNIT_MHZ) / 32, (mp.mpf("0.017") / UNIT_MHZ) / 32),
}
# Sensitivity check of plan section 6.3 only: the same D* with the gap uncertainties added
# linearly instead of in quadrature (A1 script output section 2: 0.052 + 0.0060 = 0.0580 MHz for
# 2^3S; 2^3P: theory 0.016 MHz + experiment 0.0062 MHz = 0.0222 MHz).
D_STAR_LINEAR = {
    "S": (D_STAR["S"][0], (mp.mpf("0.0580") / UNIT_MHZ) / 32),
    "P": (D_STAR["P"][0], (mp.mpf("0.0222") / UNIT_MHZ) / 32),
}
# YPP22a Sec. IV (text before its Table 2): the omitted Wichmann-Kroll term is below 1e-5 in
# G_vpscr for the n = 2 states at Z = 40 and "diminishes quickly" as Z decreases.
WK_BOUND_VPSCR_Z40 = mp.mpf("1e-5")


def half_unit(printed):
    """Half a unit in the last printed digit of a decimal string such as '-0.047 409 30'."""
    s = printed.replace(" ", "").replace("\\,", "").split("(")[0]
    if "/" in s or "." not in s:
        return mp.mpf(0)  # exact entries such as 0 or 1/16
    return mp.mpf(5) * mp.mpf(10) ** (-(len(s.split(".")[1]) + 1))


def stated_or_half_unit(row):
    if row["uncertainty"]:
        return mp.mpf(row["uncertainty"])
    return half_unit(row["printed"])


def read_uncertainties(filename, column, use_printed_rounding=False):
    """{Z: uncertainty} for one state, Feynman-gauge rows only. Never returns a value."""
    out = {}
    with open(DATA / filename, newline="") as fh:
        for row in csv.DictReader(fh):
            if row["column"] != column or row["variant"] != "":
                continue
            z = int(row["row"].split("=")[1])
            if use_printed_rounding:
                out[z] = half_unit(row["printed"])
            else:
                out[z] = mp.mpf(row["uncertainty"])
            row.clear()  # drop the value fields at once; they are not used
    return out


def read_coefficient_rows(filename):
    with open(DATA / filename, newline="") as fh:
        return list(csv.DictReader(fh))


def coefficient_roundings(state):
    """Half units (or stated uncertainties) of the published coefficients used in the plan."""
    _, row5, prefix, sp = STATES[state]
    t4 = {(r["row"], r["column"]): r for r in read_coefficient_rows("YPP22a_table4_two_photon_coefficients.csv")}
    t5 = {(r["row"], r["column"]): r for r in read_coefficient_rows("YPP22a_table5_expansion_coefficients.csv")}
    t23 = {(r["row"], r["column"]): r for r in read_coefficient_rows("YPP23_table2_malpha7_coefficients.csv")}
    qc = {r["column"]: r for r in read_coefficient_rows("YPP23_quoted_constants.csv") if r["column"]}
    row4 = row5 + "_1" if sp == "S" else row5
    c72_col = "2^3S E(7,2)/Z^6" if sp == "S" else "2^3P E(7,2)/Z^6"
    return {
        "a20": stated_or_half_unit(t4[(row4, "a20")]),
        "a40": stated_or_half_unit(t4[(row4, "a40")]),
        "a51": stated_or_half_unit(t5[(row5, "a51")]),
        "a50": stated_or_half_unit(t5[(row5, "a50")]),
        "a60": stated_or_half_unit(t5[(row5, "a60")]),
        "c1(7,2)": stated_or_half_unit(t23[("c_1", c72_col)]),
        "c1(7,1)": stated_or_half_unit(t23[("c_1", prefix + " E(7,1)/Z^6")]),
        "delta1": stated_or_half_unit(qc["2^3S" if sp == "S" else "2^3P"]),
        "c1(7,0)": stated_or_half_unit(t23[("c_1", prefix + " E(7,0)/Z^6")]),
    }


def coefficient_shapes(x):
    """dy/d(coefficient) at x = Z alpha for y = G_nlog (A3 equations R1-R4)."""
    L = mp.log(1 / x**2)
    return {
        "a20": -1 / x**5,
        "a40": -1 / x**3,
        "a51": -L / x**2,
        "a50": -1 / x**2,
        "a60": -1 / x,
        "c1(7,2)": -(L**2),
        "c1(7,1)": -L,
        "delta1": -(mp.mpf(427) / 192 - mp.log(2)) * x * L,
    }


def point_uncertainties(state):
    col = STATES[state][0]
    u_se = read_uncertainties("YPP22a_table1_screened_self_energy.csv", col)
    u_vp = read_uncertainties("YPP22a_table2_screened_vacuum_polarization.csv", col, use_printed_rounding=True)
    u_2ph = read_uncertainties("YPP22a_table3_two_photon_exchange.csv", col)
    rows = []
    for z in Z_ALL:
        x = z * ALPHA
        parts = (u_se[z] / x**2, u_vp[z] / x**2, u_2ph[z] / (E_H_EV * x**5))
        rows.append((z, x, parts, sum(parts)))
    return rows


def parameter_weights(xs, us, basis, index=0):
    """c with p_index = sum_i c_i y_i for the weighted (1/u_i^2) least-squares fit
    y(x) = sum_k p_k basis[k](x). The weights do not depend on the data values y_i."""
    n, m = len(xs), len(basis)
    A = mp.matrix(n, m)
    for i, x in enumerate(xs):
        for k, f in enumerate(basis):
            A[i, k] = f(x) / us[i]  # rows scaled by 1/u_i (weighted least squares)
    Minv = (A.T * A) ** -1
    c = []
    for i in range(n):
        s = mp.mpf(0)
        for k in range(m):
            s += Minv[index, k] * A[i, k]
        c.append(s / us[i])
    return c


def poly_basis(degree):
    return [(lambda k: (lambda x: x**k))(k) for k in range(degree + 1)]


def logL(x):
    return mp.log(1 / x**2)


# Fit forms of A3 section 5.1: polynomials F1-F4 and the log-aware variants G1, G2.
FORMS = {
    "F1: b0 + b1 x": poly_basis(1),
    "F2: + b2 x^2": poly_basis(2),
    "F3: + b3 x^3": poly_basis(3),
    "F4: + b4 x^4": poly_basis(4),
    "G1: b0 + b1 x + b2 x^2 L": [lambda x: 1, lambda x: x, lambda x: x**2 * logL(x)],
    "G2: b0 + b1 x + b2 x^2 L^2": [lambda x: 1, lambda x: x, lambda x: x**2 * logL(x) ** 2],
}
# Secondary analysis X2 (A3 section 7): free single-log coefficient, fitted to
# G^(7+) - c1(7,2) L^2 - c1(8,1) x L = bL L + b0 + b1 x [+ b2 x^2]; index 0 is bL.
FREE_LOG_FORMS = {
    "X2 (primary form): bL L + b0 + b1 x": [logL, lambda x: 1, lambda x: x],
    "X2 with a quadratic term: bL L + b0 + b1 x + b2 x^2": [logL, lambda x: 1, lambda x: x, lambda x: x**2],
}


def target(state):
    """T = c1(7,0) - c1(7,0)(2loop), c1(7,0)(2loop) = (B50/pi^2)(1 + delta_l0/n^3), n = 2 (YPP23).
    Arithmetic on published numbers only (YPP23 Table 2 and the B50 quoted in its text)."""
    _, _, prefix, sp = STATES[state]
    t23 = {(r["row"], r["column"]): r for r in read_coefficient_rows("YPP23_table2_malpha7_coefficients.csv")}
    qc = [r for r in read_coefficient_rows("YPP23_quoted_constants.csv") if not r["column"]]
    b50 = mp.mpf(qc[0]["value"])
    c10 = mp.mpf(t23[("c_1", prefix + " E(7,0)/Z^6")]["value"])
    factor = (1 + mp.mpf(1) / 8) if sp == "S" else mp.mpf(1)
    two_loop = b50 / mp.pi**2 * factor
    return c10, two_loop, c10 - two_loop


def target_uncertainty(state):
    sp = STATES[state][3]
    r = coefficient_roundings(state)
    b50_half = mp.mpf("0.000005")
    factor = (1 + mp.mpf(1) / 8) if sp == "S" else mp.mpf(1)
    return r["c1(7,0)"] + b50_half * factor / mp.pi**2


def design(state):
    pts = point_uncertainties(state)
    rnd = coefficient_roundings(state)
    sp = STATES[state][3]
    dstar, u_dstar = D_STAR[sp]
    u_t = target_uncertainty(state)
    results = []
    for rname, zmax in RANGES.items():
        sel = [p for p in pts if p[0] <= zmax]
        xs = [p[1] for p in sel]
        us = [p[3] for p in sel]
        for fname, basis in FORMS.items():
            d = fname
            if len(sel) - len(basis) < 1:
                continue
            c = parameter_weights(xs, us, basis)
            u_data = sum(abs(ci) * ui for ci, ui in zip(c, us))
            sigma = mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c, us)))
            u_coef = mp.mpf(0)
            per_coef = {}
            for name in ("a20", "a40", "a51", "a50", "a60", "c1(7,2)", "c1(7,1)", "delta1"):
                shift = sum(ci * coefficient_shapes(x)[name] for ci, x in zip(c, xs)) * rnd[name]
                per_coef[name] = abs(shift)
                u_coef += abs(shift)
            u_min = u_data + u_coef + u_t
            results.append(dict(range=rname, d=d, n=len(sel), dof=len(sel) - len(basis), c=c,
                                u_data=u_data, sigma=sigma, u_coef=u_coef, per_coef=per_coef,
                                u_t=u_t, u_min=u_min, ratio=abs(dstar) / u_min))
    free = []
    sel = pts  # range A only
    xs = [p[1] for p in sel]
    us = [p[3] for p in sel]
    for fname, basis in FREE_LOG_FORMS.items():
        c = parameter_weights(xs, us, basis, index=0)
        free.append((fname, sum(abs(ci) * ui for ci, ui in zip(c, us)),
                     mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c, us)))))
    return pts, results, dstar, u_dstar, free


def fmt(v, n=4):
    return mp.nstr(v, n, min_fixed=-3, max_fixed=3)


def report():
    print("# A3 design calculation (uncertainties only; no all-order values were read)")
    print()
    print("Constants: alpha^-1 = 137.035999084, E_h = 27.211386245988 eV (CODATA 2018).")
    print("Units: the function G, m alpha^2 (Z alpha)^5 = alpha^7 m Z^5. At Z = 2 a shift dG moves the level by 32 dG alpha^7 m.")
    print()
    for sp, (d, u) in D_STAR.items():
        label = "2^3S_1" if sp == "S" else "2^3P_0 and 2^3P_2"
        print(f"Gap-equivalent deviation D* for {label}: {fmt(d)} +- {fmt(u, 2)}")
    for state in STATES:
        pts, results, dstar, u_dstar, free = design(state)
        print()
        print(f"## {state}")
        print()
        print("Per-point uncertainty of G_nlog (linear sum), and its three parts:")
        print("| Z | x = Z alpha | from G_sescr | from G_vpscr rounding | from dE_2ph | u_i |")
        print("|---|---|---|---|---|---|")
        for z, x, parts, tot in pts:
            print(f"| {z} | {fmt(x, 5)} | {fmt(parts[0], 3)} | {fmt(parts[1], 3)} | {fmt(parts[2], 3)} | {fmt(tot, 3)} |")
        print()
        c10, two_loop, t = target(state)
        print(f"Target T = c1(7,0) - c1(7,0)(2loop) = {fmt(c10, 6)} - ({fmt(two_loop, 7)}) = {fmt(t, 6)}; "
              f"u_T = {fmt(results[0]['u_t'], 3)}")
        print()
        print("| Range | fit form | points | dof | u_data (linear) | sigma (quadrature) | u_coef | U_min | abs(D*)/U_min | largest coefficient effect |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for r in results:
            big = max(r["per_coef"], key=lambda k: r["per_coef"][k])
            print(f"| {r['range']} | {r['d']} | {r['n']} | {r['dof']} | {fmt(r['u_data'], 3)} | {fmt(r['sigma'], 3)} | "
                  f"{fmt(r['u_coef'], 3)} | {fmt(r['u_min'], 3)} | {fmt(r['ratio'], 3)} | {big} {fmt(r['per_coef'][big], 2)} |")
        print()
        print("Secondary analysis X2 (free single-log coefficient bL, range A): data uncertainty of bL")
        print("| Fit form | u_data(bL) (linear) | sigma(bL) (quadrature) |")
        print("|---|---|---|")
        for fname, ul, sl in free:
            print(f"| {fname} | {fmt(ul, 3)} | {fmt(sl, 3)} |")


PRIMARY = ("A (Z 10-40, 12 points)", "F2: + b2 x^2")


def admissible_set(all_results, quadrature=False):
    """A3 section 5.3: a variant (range, form) is admissible if U_min <= |D*_s|/2 for every
    state. U_min = u_data + u_coef + u_T uses no data values, so neither does this set.
    With quadrature=True, u_data is the quadrature value (secondary analysis X1)."""
    keys = [(r["range"], r["d"]) for r in all_results[next(iter(STATES))][1]]
    out = []
    for key in keys:
        ok = True
        for state in STATES:
            _, results, dstar, _, _ = all_results[state]
            r = next(r for r in results if (r["range"], r["d"]) == key)
            u_min = r["sigma"] + r["u_coef"] + r["u_t"] if quadrature else r["u_min"]
            ok = ok and u_min <= abs(dstar) / 2
        if ok:
            out.append(key)
    return out


def joint_design(all_results, quadrature=False, d_star_table=None):
    """Section 6.4 and 8 of the plan, primary fit, with u_model = 0 (its smallest value).
    U_bar_min = mean over the three states of U_min (or of sigma + u_coef + u_T for X1);
    D_bar* and u_bar* = means of D*_s and u(D*_s). Returns the thresholds of section 8."""
    us, ds, uds = [], [], []
    for state in STATES:
        _, results, dstar, u_dstar, _ = all_results[state]
        if d_star_table is not None:
            dstar, u_dstar = d_star_table[STATES[state][3]]
        r = next(r for r in results if (r["range"], r["d"]) == PRIMARY)
        data = r["sigma"] if quadrature else r["u_data"]
        us.append(data + r["u_coef"] + r["u_t"])
        ds.append(dstar)
        uds.append(u_dstar)
    u_bar = sum(us) / 3
    d_bar = sum(ds) / 3
    ud_bar = sum(uds) / 3
    return dict(
        u_bar=u_bar, d_bar=d_bar, ud_bar=ud_bar,
        # "disagree" needs |D_bar| > 3 U_bar.
        disagree_min=3 * u_bar,
        # O1 (disagree and gap-compatible): D_bar < -3 U_bar and |D_bar - D_bar*| <= U_bar + u_bar*.
        o1_low=d_bar - (u_bar + ud_bar), o1_high=min(-3 * u_bar, d_bar + u_bar + ud_bar),
        # The O1 window is non-empty only if D_bar* - U_bar - u_bar* < -3 U_bar, that is
        # U_bar < (|D_bar*| + u_bar*) / 2 (D_bar* < 0).
        o1_needs_u_below=(abs(d_bar) + ud_bar) / 2,
        o1_u_model_room=(abs(d_bar) + ud_bar) / 2 - u_bar,
        # O5 (agree and gap-excluded): |D_bar| <= U_bar and |D_bar - D_bar*| > 3 (U_bar + u_bar*).
        # By the triangle inequality this needs U_bar + |D_bar*| > 3 (U_bar + u_bar*), that is
        # U_bar < (|D_bar*| - 3 u_bar*) / 2.
        o5_needs_u_below=(abs(d_bar) - 3 * ud_bar) / 2,
        # The 1U intervals around 0 and around D_bar* are disjoint only if
        # 2 U_bar + u_bar* < |D_bar*|, i.e. U_bar < (|D_bar*| - u_bar*) / 2.
        separate_needs_u_below=(abs(d_bar) - ud_bar) / 2,
        u_model_room=(abs(d_bar) - ud_bar) / 2 - u_bar,
    )


def report_joint(all_results):
    print()
    print("## Admissible variants and joint design (plan sections 5.3, 6.4 and 8)")
    print()
    v = admissible_set(all_results)
    print("Admissible set V (U_min <= |D*_s|/2 for all three states): "
          + ", ".join(f"{rng.split(' ')[0]}-{form.split(':')[0]}" for rng, form in v))
    v1 = admissible_set(all_results, quadrature=True)
    print("Admissible set for X1 (the same rule with u_data in quadrature): "
          + ", ".join(f"{rng.split(' ')[0]}-{form.split(':')[0]}" for rng, form in v1))
    for label, quad, table in (("Primary rule (u_data linear)", False, None),
                               ("X1 (u_data in quadrature)", True, None),
                               ("Sensitivity (plan 6.3): primary rule, u(D*) added linearly", False, D_STAR_LINEAR)):
        j = joint_design(all_results, quadrature=quad, d_star_table=table)
        print()
        print(f"{label}, primary fit A-F2, with u_model = 0:")
        print(f"- U_bar_min = {fmt(j['u_bar'], 4)}; D_bar* = {fmt(j['d_bar'], 4)}; u_bar* = {fmt(j['ud_bar'], 3)}")
        print(f"- 'disagree' needs |D_bar| > 3 U_bar >= {fmt(j['disagree_min'], 3)}")
        if j["o1_low"] < j["o1_high"]:
            print(f"- O1 needs D_bar between {fmt(j['o1_low'], 3)} and {fmt(j['o1_high'], 3)} (u_model = 0); "
                  "the window shrinks as u_model grows")
        else:
            print("- O1 is impossible even with u_model = 0")
        print(f"- O1 is possible only while U_bar < (|D_bar*| + u_bar*)/2 = {fmt(j['o1_needs_u_below'], 4)}, "
              f"i.e. mean u_model < {fmt(j['o1_u_model_room'], 3)}")
        print(f"- O5 needs U_bar < (|D_bar*| - 3 u_bar*)/2 = {fmt(j['o5_needs_u_below'], 4)}; "
              f"U_bar >= {fmt(j['u_bar'], 4)}, so O5 is "
              + ("possible only if u_model is small" if j["u_bar"] < j["o5_needs_u_below"] else "impossible"))
        print(f"- 0 and D_bar* have disjoint 1U intervals only if U_bar < (|D_bar*| - u_bar*)/2 = "
              f"{fmt(j['separate_needs_u_below'], 4)}, i.e. mean u_model < {fmt(j['u_model_room'], 3)}")
    print()
    print("Wichmann-Kroll term omitted by YPP22a (plan section 2.1): bound at Z = 40, 1e-5 in G_vpscr, is "
          f"{fmt(wk_bound_in_g(), 3)} in G_nlog. If every point were off by this amount in the direction that "
          "hurts most (an envelope that assumes the term in G_vpscr falls at least as fast as x^2 toward low Z; YPP22a says it 'diminishes quickly'), b0 of the primary fit A-F2 would move by at most:")
    for state in STATES:
        _, results, _, _, _ = all_results[state]
        r = next(r for r in results if (r["range"], r["d"]) == PRIMARY)
        shift = sum(abs(ci) for ci in r["c"]) * wk_bound_in_g()
        # A term that is smooth in x, B (x/x_40)^k with |B| at most the bound: its effect on b0 is
        # B * sum_i c_i (x_i/x_40)^k (exactly B for k = 0, zero for k = 1, 2 because F2 fits them).
        xs = [z * ALPHA for z in Z_ALL]
        smooth = max(abs(sum(ci * (x / xs[-1]) ** k for ci, x in zip(r["c"], xs))) for k in range(5)) * wk_bound_in_g()
        print(f"- {state}: {fmt(shift, 3)} ({fmt(100 * shift / r['u_min'], 2)}% of U_min); "
              f"for a term B (x/x_40)^k with k = 0 to 4: at most {fmt(smooth, 3)}")


def wk_bound_in_g():
    """YPP22a's Wichmann-Kroll bound at Z = 40 in G_vpscr, divided by x^2 as in equation R3."""
    return WK_BOUND_VPSCR_Z40 / (40 * ALPHA) ** 2


def main():
    report()
    report_joint({state: design(state) for state in STATES})


if __name__ == "__main__":
    main()
