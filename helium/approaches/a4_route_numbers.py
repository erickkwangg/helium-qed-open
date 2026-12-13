#!/usr/bin/env python3
"""Precision targets for the independent routes compared in task A4 (helium/approaches/A4_routes.md).

What this computes, and what it does not:

- Arithmetic on published numbers: the helium 2^3S gap in the units each route works in.
- Design calculations in the style of A3 (a3_design.py): how precise the extrapolation of the
  one-loop 1/Z^1 remainder G_nlog to Z = 0 would become if new all-order points at low Z were
  added, and how precisely the primary fit's slope fixes the 1/Z^1 one-loop alpha^8 constant.
  These use only the Z grid and the published *uncertainties* of YPP22a Tables 1-3, never their
  values (tests/test_a4_route_numbers.py garbles every value and checks that nothing changes).

No QED correction is computed and nothing is compared with a published value.

Run from the repository root:  python helium/approaches/a4_route_numbers.py
"""

import importlib.util
import pathlib

import mpmath as mp

mp.mp.dps = 50

ROOT = pathlib.Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("a3_design", ROOT / "helium" / "approaches" / "a3_design.py")
a3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(a3)

# Published inputs (each with its source).
RINF_C_MHZ = mp.mpf("3.2898419602508e9")  # R_inf c in MHz, PYP21 Table 6 caption (A1 section 8)
ALPHA_PYP21 = 1 / mp.mpf("137.035999206")  # PYP21 Table 6 caption (A1 section 8)
E_I_EXP = mp.mpf("1152842742.7082")  # MHz, C25 Table 4 "This measurement" (claim T-001)
E_I_TH = mp.mpf("1152842742.231")  # MHz, PYP21 Table 6 2^3S total (claims T-001, T-003)
U_ALPHA8 = {"S": mp.mpf("0.052"), "P": mp.mpf("0.016")}  # MHz, PYP21 Table 6 alpha^8 rows (T-003)
# Nonrelativistic 2^3S energy, Aznabaev, Bekbaev & Korobov, PRA 98, 012510 (2018), Table II
# (arXiv:1810.11288), as cited in helium/wavefunctions/convergence.md (task S8).
E_NR_23S = mp.mpf("2.17522937823679130573897827820681125")
# Jeszenszki, Ferenc & Matyus, arXiv:2110.06638v4, abstract: the variational no-pair
# Dirac-Coulomb computation "aims for a parts-per-billion convergence of the energy".
PPB = mp.mpf("1e-9")

NEW_POINT_SETS = {
    "Z = 2 only": [2],
    "Z = 5-9": [5, 6, 7, 8, 9],
    "Z = 2-9": [2, 3, 4, 5, 6, 7, 8, 9],
}
LOG_COEFFICIENTS = ("c1(7,2)", "c1(7,1)", "delta1")
LOWER_ORDER_COEFFICIENTS = ("a20", "a40", "a51", "a50", "a60")


def fmt(v, n=3):
    return mp.nstr(v, n, min_fixed=-4, max_fixed=4)


def gap_units():
    unit7 = 2 * RINF_C_MHZ * ALPHA_PYP21**5  # 1 alpha^7 m in MHz
    unit8 = unit7 * ALPHA_PYP21
    e_h = 2 * RINF_C_MHZ  # 1 hartree in MHz
    gap = E_I_EXP - E_I_TH
    return dict(unit7=unit7, unit8=unit8, e_h=e_h, gap=gap, gap7=gap / unit7, gap8=gap / unit8,
                gap_eh=gap / e_h, rel=gap / e_h / E_NR_23S, ppb_mhz=PPB * E_NR_23S * e_h)


def fit_uncertainty(state, new_z, new_u, index=0):
    """Linear (PREREGISTRATION.md section 2) and quadrature data uncertainty of parameter `index`
    of the primary fit form A-F2 (b0 + b1 x + b2 x^2), on A3's 12 points plus new points at the
    charges new_z with uncertainties new_u (units of G, m alpha^2 (Z alpha)^5).
    Also returns the coefficient-rounding part for the logarithmic coefficients only."""
    pts = a3.point_uncertainties(state)
    xs = [p[1] for p in pts] + [z * a3.ALPHA for z in new_z]
    us = [p[3] for p in pts] + list(new_u)
    c = a3.parameter_weights(xs, us, a3.poly_basis(2), index=index)
    u_lin = sum(abs(ci) * ui for ci, ui in zip(c, us))
    u_quad = mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c, us)))
    rnd = a3.coefficient_roundings(state)
    u_logcoef = sum(abs(sum(ci * a3.coefficient_shapes(x)[n] for ci, x in zip(c, xs))) * rnd[n]
                    for n in LOG_COEFFICIENTS)
    return u_lin, u_quad, u_logcoef, c, xs


def u_total(state, new_z, u_new):
    u_lin, _, u_logcoef, _, _ = fit_uncertainty(state, new_z, [u_new] * len(new_z))
    return u_lin + u_logcoef + a3.target_uncertainty(state)


def u_parts(state, xs, us, index=0):
    """(linear u_data, log-coefficient roundings, lower-order a20-a60 roundings) for parameter
    `index` of the A-F2 fit on points xs with uncertainties us."""
    c = a3.parameter_weights(xs, us, a3.poly_basis(2), index=index)
    u_lin = sum(abs(ci) * ui for ci, ui in zip(c, us))
    rnd = a3.coefficient_roundings(state)

    def rounding(names):
        return sum(abs(sum(ci * a3.coefficient_shapes(x)[n] for ci, x in zip(c, xs))) * rnd[n] for n in names)

    return u_lin, rounding(LOG_COEFFICIENTS), rounding(LOWER_ORDER_COEFFICIENTS)


def mean_u_with_new(new_z, u_new):
    """Mean over the three states of U_min (no a20-a60 roundings) with new points at u_new."""
    return sum(u_total(state, new_z, u_new) for state in a3.STATES) / len(a3.STATES)


def first_crossing(new_z, level):
    """Smallest-u crossing of mean U_min = level, scanning u_new upward from 1e-6 (the curve rises
    from ~0, can overshoot the no-new-points value, and returns to it as u_new -> infinity)."""
    grid = [mp.mpf(10) ** (-6 + k * mp.mpf(6) / 60) for k in range(61)]
    prev = grid[0]
    if mean_u_with_new(new_z, prev) > level:
        return None
    for u in grid[1:]:
        if mean_u_with_new(new_z, u) > level:
            lo, hi = prev, u
            for _ in range(30):
                mid = mp.sqrt(lo * hi)
                if mean_u_with_new(new_z, mid) > level:
                    hi = mid
                else:
                    lo = mid
            return lo
        prev = u
    return None


def main():
    g = gap_units()
    print("# A4 route arithmetic and design numbers (no QED computed; no all-order value read)")
    print()
    print("## 1. The 2^3S gap in each route's units")
    print()
    print(f"Gap E_I(exp) - E_I(theory) = {fmt(g['gap'], 4)} MHz (C25 Table 4, PYP21 Table 6).")
    print(f"1 alpha^7 m = 2 R_inf c alpha^5 = {fmt(g['unit7'], 7)} MHz; 1 alpha^8 m = {fmt(g['unit8'] * 1000, 5)} kHz;"
          f" 1 hartree = {fmt(g['e_h'], 12)} MHz (PYP21 constants).")
    print(f"Gap = {fmt(g['gap7'], 4)} alpha^7 m = {fmt(g['gap8'], 3)} alpha^8 m = {fmt(g['gap_eh'], 4)} hartree.")
    print(f"Gap / |E_NR(2^3S)| = {fmt(g['rel'], 3)} (relative precision of a total-energy calculation that"
          f" resolves the gap once).")
    print(f"Route (ii), variational all-order: 1 ppb of |E(2^3S)| = {fmt(g['ppb_mhz'], 4)} MHz ="
          f" {fmt(g['ppb_mhz'] / g['gap'], 3)} times the gap.")
    print(f"  'Disagree' for a gap-sized error needs U <= gap/3 = {fmt(g['gap7'] / 3, 3)} alpha^7 m = {fmt(g['gap'] / 3, 3)} MHz,"
          f" a relative {fmt(g['rel'] / 3, 3)}, {fmt(PPB / (g['rel'] / 3), 3)} times finer than 1 ppb.")
    print(f"  Resolving one fifth of the gap needs a relative precision of {fmt(g['rel'] / 5, 3)},"
          f" {fmt(PPB / (g['rel'] / 5), 3)} times finer than 1 ppb.")
    print()

    print("## 2. Routes (ii) and (iii): the one-loop 1/Z^1 remainder, all orders in Z alpha")
    print()
    print("Units: G_nlog and D* in m alpha^2 (Z alpha)^5; G_2elQED in m alpha^2 (Z alpha)^3 (YPP22a eq3).")
    print("A shift D in G_nlog is a shift D x^2 in G_2elQED at x = Z alpha.")
    print()
    print("| State | D* (gap-sized) | as a shift of G_2elQED at Z = 2 | u(G_nlog) at Z = 10 (A3) |"
          " the same as an absolute u(G_2elQED) | A3 primary U_min | the same without the a20-a60 roundings |")
    print("|---|---|---|---|---|---|---|")
    base = {}
    for state in a3.STATES:
        sp = a3.STATES[state][3]
        dstar, u_dstar = a3.D_STAR[sp]
        pts = a3.point_uncertainties(state)
        z10 = [p for p in pts if p[0] == 10][0]
        abs10 = z10[3] * z10[1] ** 2
        x2 = 2 * a3.ALPHA
        primary = [r for r in a3.design(state)[1] if (r["range"], r["d"]) == a3.PRIMARY][0]["u_min"]
        u0 = u_total(state, [], mp.mpf(1))
        base[state] = dict(dstar=dstar, u_dstar=u_dstar, abs10=abs10, u0=u0, primary=primary)
        print(f"| {state} | {fmt(dstar, 4)} | {fmt(abs(dstar) * x2**2, 3)} | {fmt(z10[3], 3)} | {fmt(abs10, 3)} |"
              f" {fmt(primary, 4)} | {fmt(u0, 4)} |")
    n = len(a3.STATES)
    d_bar = sum(abs(b["dstar"]) for b in base.values()) / n
    u_bar = sum(b["u_dstar"] for b in base.values()) / n
    goal1, goal2 = d_bar / 3, (d_bar - 3 * u_bar) / 2
    mean_primary = sum(b["primary"] for b in base.values()) / n
    mean_u0 = sum(b["u0"] for b in base.values()) / n
    mean_abs10 = sum(b["abs10"] for b in base.values()) / n
    print()
    print(f"Joint (mean over the three states, as A3 section 6.4): |D*| mean = {fmt(d_bar, 4)}, u(D*) mean = {fmt(u_bar, 2)}.")
    print(f"Goal 1, mean U_min <= |D*|/3 = {fmt(goal1, 4)}: a gap-sized deviation could reach 'disagree' (A3 section 6.2).")
    print(f"Goal 2, mean U_min <= (|D*| - 3 u(D*))/2 = {fmt(goal2, 4)}: 'agree' and 'gap-excluded' (O5) can hold together")
    print("(A3 section 8, item 2). Room = goal - mean U_min is what is left for u_model; negative means unreachable.")
    print(f"A3 primary: mean U_min = {fmt(mean_primary, 4)}; without the a20-a60 roundings {fmt(mean_u0, 4)}.")
    print()
    print("Design: the primary fit A-F2 of A3 (b0 + b1 x + b2 x^2) on A3's 12 points (Z = 10-40) plus new")
    print("all-order points with a common uncertainty u_new in G_nlog. U_min = linear u_data + roundings of")
    print("c1(7,2), c1(7,1), delta1 + u_T, as in A3, with no u_model. The lower-order coefficients a20, a40,")
    print("a51, a50, a60 are assumed known to enough digits (last table of this section).")
    print()
    print("| new points | u_new (G_nlog) | absolute u(G_2elQED) at the lowest new Z | ratio to the Z = 10 absolute u (mean) |"
          " mean U_min | room under goal 1 | room under goal 2 |")
    print("|---|---|---|---|---|---|---|")
    for label, new_z in NEW_POINT_SETS.items():
        xmin = min(new_z) * a3.ALPHA
        for u_new in ("0.1", "0.03", "0.01", "0.003", "0.001"):
            u_new = mp.mpf(u_new)
            mean_u = sum(u_total(state, new_z, u_new) for state in a3.STATES) / n
            print(f"| {label} | {fmt(u_new, 2)} | {fmt(u_new * xmin**2, 2)} | {fmt(u_new * xmin**2 / mean_abs10, 2)} |"
                  f" {fmt(mean_u, 3)} | {fmt(goal1 - mean_u, 2)} | {fmt(goal2 - mean_u, 2)} |")
    print()
    print("Same design, but the new points carry the Z = 10 absolute uncertainty of G_2elQED (YPP22a-level")
    print("absolute precision extended to lower Z, so u_new = u_abs(Z = 10) / x^2 grows as Z falls):")
    print()
    print("| new points | mean U_min | A3 primary, without the a20-a60 roundings |")
    print("|---|---|---|")
    for label, new_z in NEW_POINT_SETS.items():
        tot = mp.mpf(0)
        for state in a3.STATES:
            b = base[state]
            new_u = [b["abs10"] / (z * a3.ALPHA) ** 2 for z in new_z]
            u_lin, _, u_logcoef, _, _ = fit_uncertainty(state, new_z, new_u)
            tot += u_lin + u_logcoef + a3.target_uncertainty(state)
        print(f"| {label} | {fmt(tot / n, 3)} | {fmt(mean_u0, 3)} |")
    print()
    print("Thresholds for the new points, as a fraction of the mean Z = 10 absolute u(G_2elQED): the largest")
    print("u_new at which the mean U_min (no a20-a60 roundings) is still at most the no-new-points value")
    print(f"({fmt(mean_u0, 4)}, break-even) or at most goal 1 ({fmt(goal1, 4)}), with u_model = 0.")
    print()
    print("| new points | break-even u_new | as a fraction | goal-1 u_new | as a fraction |")
    print("|---|---|---|---|---|")
    for label, new_z in NEW_POINT_SETS.items():
        xmin = min(new_z) * a3.ALPHA
        row = [label]
        for level in (mean_u0, goal1):
            u = first_crossing(new_z, level)
            row += ["none", "-"] if u is None else [fmt(u, 2), "1/" + fmt(mean_abs10 / (u * xmin**2), 2)]
        print("| " + " | ".join(row) + " |")
    print()
    print("Alternative to new points: a more precise two-photon exchange at the existing points (Z = 10-40).")
    print("The two-photon-exchange part of each point's uncertainty (A3 section 4) is divided by f; the")
    print("other parts are unchanged. Mean over the three states:")
    print()
    print("| f | mean U_min without the a20-a60 roundings | with them | room under goal 1 | room under goal 2 |")
    print("|---|---|---|---|---|")
    for f in (1, 2, 3, 5, 10):
        without = with_r = mp.mpf(0)
        for state in a3.STATES:
            pts = a3.point_uncertainties(state)
            xs = [p[1] for p in pts]
            us = [p[2][0] + p[2][1] + p[2][2] / f for p in pts]
            u_lin, u_log, u_low = u_parts(state, xs, us)
            u_t = a3.target_uncertainty(state)
            without += u_lin + u_log + u_t
            with_r += u_lin + u_log + u_low + u_t
        without, with_r = without / n, with_r / n
        print(f"| {f} | {fmt(without, 3)} | {fmt(with_r, 3)} | {fmt(goal1 - with_r, 2)} | {fmt(goal2 - with_r, 2)} |")
    print()
    print("Digits the lower-order coefficients would need, at the lowest new charge: the rounding d of a")
    print("coefficient moves the point by |dG_nlog/d coefficient| d, so d <= u_new / |shape| keeps that")
    print("below u_new. Shapes from A3 equations R1-R4 (a3_design.coefficient_shapes); u_new = 0.01 here.")
    print()
    print("| lowest new Z | " + " | ".join(f"d({n})" for n in LOWER_ORDER_COEFFICIENTS) + " |")
    print("|---|" + "---|" * len(LOWER_ORDER_COEFFICIENTS))
    for z in (2, 5):
        sh = a3.coefficient_shapes(z * a3.ALPHA)
        print(f"| {z} | " + " | ".join(fmt(mp.mpf("0.01") / abs(sh[n]), 2) for n in LOWER_ORDER_COEFFICIENTS) + " |")
    print()

    print("## 3. Route (iv): the 1/Z^1 one-loop alpha^8 constant from the slope of the same fit")
    print()
    print("In G_nlog = b0 + b1 x + b2 x^2, the slope b1 carries the non-logarithmic 1/Z^1 one-loop alpha^8")
    print("constant (the alpha^8 1/Z^1 logarithm c1(8,1) x L is subtracted in G_nlog). Its contribution")
    print("to the Z = 2 level is alpha^8 m Z^6 b1 = 64 b1 alpha^8 m. Design uncertainty of b1 (no data):")
    print()
    print("| State | new points | u_data(b1), linear | quadrature | linear, at Z = 2 (kHz) |"
          " quadrature, at Z = 2 (kHz) | alpha^8 estimate's own u (kHz, PYP21 Table 6) |")
    print("|---|---|---|---|---|---|---|")
    for state in a3.STATES:
        sp = a3.STATES[state][3]
        for label, new_z, new_u in (("none (A3 primary)", [], []),
                                    ("Z = 2-9 at u_new = 0.01", NEW_POINT_SETS["Z = 2-9"], [mp.mpf("0.01")] * 8)):
            u_lin, u_quad, _, _, _ = fit_uncertainty(state, new_z, new_u, index=1)
            k_lin = 64 * u_lin * g["unit8"] * 1000
            k_quad = 64 * u_quad * g["unit8"] * 1000
            print(f"| {state} | {label} | {fmt(u_lin, 3)} | {fmt(u_quad, 3)} | {fmt(k_lin, 3)} | {fmt(k_quad, 3)} |"
                  f" {fmt(U_ALPHA8[sp] * 1000, 2)} |")
    print()
    print("Model sensitivity: the shift of b0 and b1 of the same fit (A3's 12 points) if the data contained an")
    print("extra term t(x) with unit coefficient that the quadratic form cannot represent (L = ln[(Z alpha)^-2]):")
    print()
    print("| State | t(x) | shift of b0 | shift of b1 | b1 shift at Z = 2 (kHz) |")
    print("|---|---|---|---|---|")
    terms = {"x^2 L": lambda x: x**2 * a3.logL(x), "x^2 L^2": lambda x: x**2 * a3.logL(x) ** 2,
             "x^2 L^3": lambda x: x**2 * a3.logL(x) ** 3}
    for state in a3.STATES:
        pts = a3.point_uncertainties(state)
        xs = [p[1] for p in pts]
        us = [p[3] for p in pts]
        c0 = a3.parameter_weights(xs, us, a3.poly_basis(2), index=0)
        c1 = a3.parameter_weights(xs, us, a3.poly_basis(2), index=1)
        for name, t in terms.items():
            d0 = sum(ci * t(x) for ci, x in zip(c0, xs))
            d1 = sum(ci * t(x) for ci, x in zip(c1, xs))
            print(f"| {state} | {name} | {fmt(d0, 3)} | {fmt(d1, 3)} | {fmt(64 * d1 * g['unit8'] * 1000, 3)} |")
    print()
    print("Note: the alpha^8 estimate's u is for the whole alpha^8 term (one- and two-loop, all orders in")
    print("1/Z, PYP21 eq:ma8a-ma8c); the slope fixes only its one-loop 1/Z^1 part. Units of the ionization")
    print("energy and of the level differ only in the He+ part, which has no 1/Z^1 term.")


if __name__ == "__main__":
    main()
