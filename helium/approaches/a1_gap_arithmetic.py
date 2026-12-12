"""Arithmetic on published numbers for task A1, "Anatomy of the gap".

Setup-phase planning work (helium/TASKS.md, A1). It restates the published 2^3S
ionization-energy gap in the units of the alpha^7 m calculation and compares it with
the size of each published term. It computes no QED correction and compares nothing
of ours with a published value: every input is a published number, and every output
is a ratio, difference or unit conversion of published numbers.

Inputs:
  * helium/targets/reference_values.yaml (claims T-001 to T-003; C25 and PYP21 entries),
    looked up by their 'location' field.
  * QUOTED below: a few numbers that are not yet in reference_values.yaml. Each carries
    its source and location. They are single readings of the arXiv LaTeX sources made
    in task A1 and have not been blind-checked.

Run from the repository root:  python helium/approaches/a1_gap_arithmetic.py
The printed report is reproduced in helium/approaches/A1_anatomy.md.
"""

from fractions import Fraction as F
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
YAML = ROOT / "helium" / "targets" / "reference_values.yaml"

# Numbers not yet in reference_values.yaml (single readings, made in task A1, unchecked).
QUOTED = {
    # PYP21 = arXiv:2103.01037v2, Table 6 (label tab:5) caption: constants used.
    "Rinf_c_Hz": ("3.2898419602508e15", "PYP21 Table 6 caption"),
    "inv_alpha": ("137.035999206", "PYP21 Table 6 caption"),
    # PYP21 Table 7 (label tab:transition), column 'Difference' = theory - experiment, MHz.
    "d_2S_3D1": ("-0.462", "PYP21 Table 7, 2^3S-3^3D_1 (experiment: Dorrer et al. 1997)"),
    "u_2S_3D1": ("0.076", "PYP21 Table 7"),
    "d_2P0_3D1": ("-0.489", "PYP21 Table 7, 2^3P_0-3^3D_1 (experiment: Luo et al. 2016)"),
    "u_2P0_3D1": ("0.032", "PYP21 Table 7"),
    "d_2P_2S": ("0.020", "PYP21 Table 7, 2^3P-2^3S (experiment: Zheng et al. 2017)"),
    "u_2P_2S": ("0.054", "PYP21 Table 7"),
    # PYP21 Table 7: experimental values and their uncertainties, MHz.
    "nu_2P_2S_exp": ("276736495.6000", "PYP21 Table 7, 2^3P-2^3S experiment (Zheng et al. 2017)"),
    "u_nu_2P_2S_exp": ("0.0014", "PYP21 Table 7"),
    "u_nu_2S_3D1_exp": ("0.056", "PYP21 Table 7, 2^3S-3^3D_1 experiment (Dorrer et al. 1997)"),
    "u_nu_2P0_3D1_exp": ("0.028", "PYP21 Table 7, 2^3P_0-3^3D_1 experiment (Luo et al. 2016)"),
    "u_EI_3D1_th": ("0.023", "PYP21 Table 7 footnote a: E(3^3D_1) = 366 018 892.691(23) MHz (Yerokhin et al. 2020)"),
    # Cong et al., arXiv:2602.09743v1, Table 1 (label tab:DeltaE), column mu, kHz.
    "mu_He4_kHz": ("-477", "Cong et al. 2026 Table 1, 4He 2^3S_1"),
    "sig_He4_kHz": ("52", "Cong et al. 2026 Table 1"),
    "mu_He3_kHz": ("-482", "Cong et al. 2026 Table 1, 3He 2^3S_1 (experiment: Clausen et al., PRL 134, 223001 (2025))"),
    "sig_He3_kHz": ("53", "Cong et al. 2026 Table 1"),
    "exp_He4_kHz_unc": ("6.0", "Cong et al. 2026 Table 1, experimental uncertainty, 4He"),
    "exp_He3_kHz_unc": ("8.1", "Cong et al. 2026 Table 1, experimental uncertainty, 3He"),
}


def q(name):
    return F(QUOTED[name][0])


def load_yaml_records(path=YAML):
    """Minimal reader for the flat records in reference_values.yaml (PyYAML is not pinned)."""
    records, cur = [], None
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r'\s+- key: "(.*)"$', line)
        if m:
            cur = {"key": m.group(1)}
            records.append(cur)
            continue
        m = re.match(r'\s+(\w+): "(.*)"$', line)
        if m and cur is not None:
            cur[m.group(1)] = m.group(2).replace('\\\\', '\\')
    return records


def lookup(records, key, location):
    hits = [r for r in records if r["key"] == key and r.get("location") == location]
    if len(hits) != 1:
        raise KeyError(f"{key}: {location!r} matched {len(hits)} records")
    r = hits[0]
    unc = F(r["uncertainty"]) if r.get("uncertainty") else F(0)
    return F(r["value"]), unc


TERMS = [  # (label, LaTeX row name in PYP21 Table 5)
    ("E_L", "$E_L^{(7)}$"),
    ("E_SE", "$E^{(7)}_{\\rm SE}$"),
    ("E_VP", "$E^{(7)}_{\\rm VP}$"),
    ("E_rad2", "$E^{(7)}_{\\rm rad2}$"),
    ("E_rad3", "$E^{(7)}_{\\rm rad3}$"),
    ("E_exch", "$E^{(7)}_{\\rm exch}$"),
    ("E7 total", "$E^{(7)}$"),
]
STATES = ["2^3S", "2^3P", "He+(1S)"]


def table5(records):
    out = {}
    for label, row in TERMS:
        for st in STATES:
            loc = f"Table 5 (tab:ma7), row '{row}', column '{st}'"
            out[(label, st)] = lookup(records, "PYP21", loc)[0]
    return out


def gather():
    rec = load_yaml_records()
    d = {}
    d["E_I_exp"] = F("1152842742.7082")  # C25 Table 4, 'This measurement' (record checked below)
    r = [x for x in rec if x["key"] == "C25" and x.get("location") == "Table 4 (tab:2), row 'This measurement'"]
    assert len(r) == 1 and r[0]["printed"].replace(" ", "").startswith("1152842742.7082(55)"), r
    d["u_exp_stat"], d["u_exp_sys"] = F("0.0055"), F("0.0025")
    tot, u_tot = lookup(rec, "PYP21", "Table 6 (tab:5), row 'Total' in the 2^3S block, column 'Sum'")
    d["E_I_th"], d["u_th"] = -tot, u_tot
    d["a8_S"], d["u_a8_S"] = lookup(rec, "PYP21", "Table 6 (tab:5), row '$\\alpha^8$' in the 2^3S block, column 'Sum'")
    d["a8_P"], d["u_a8_P"] = lookup(rec, "PYP21", "Table 6 (tab:5), row '$\\alpha^8$' in the 2^3P block, column 'Sum'")
    d["a7_S_MHz"] = lookup(rec, "PYP21", "Table 6 (tab:5), row '$\\alpha^7$' in the 2^3S block, column 'Sum'")[0]
    d["a7_P_MHz"] = lookup(rec, "PYP21", "Table 6 (tab:5), row '$\\alpha^7$' in the 2^3P block, column 'Sum'")[0]
    d["t5"] = table5(rec)
    d["E7_MHz_S"] = lookup(rec, "PYP21", "Table 5 (tab:ma7), row '$E^{(7)}$\\,[MHz]', column '2^3S'")[0]
    # Q_1 = <4 pi delta^3(r_1)> (PYP21 Table 4): contact density, used only for its sign pattern.
    d["Q1_S"] = lookup(rec, "PYP21", "Table 4 (oprsQ1), row '$Q_1 $ $4 \\pi \\delta^3 (r_1)$', column '2^3S'")[0]
    d["Q1_P"] = lookup(rec, "PYP21", "Table 4 (oprsQ1), row '$Q_1 $ $4 \\pi \\delta^3 (r_1)$', column '2^3P'")[0]
    d["Q7_S"] = lookup(rec, "PYP21", "Table 4 (oprsQ1), row '$Q_7 $ $1/r$', column '2^3S'")[0]
    d["Q7_P"] = lookup(rec, "PYP21", "Table 4 (oprsQ1), row '$Q_7 $ $1/r$', column '2^3P'")[0]
    return d


def f(x, n=4):
    return f"{float(x):.{n}f}"


def report():
    d = gather()
    lines = []
    p = lines.append
    import math

    # 1. Units.
    alpha = 1 / q("inv_alpha")
    unit = 2 * q("Rinf_c_Hz") * alpha**5 / 10**6  # MHz per alpha^7 m (infinite nuclear mass)
    t5 = d["t5"]
    unit_tab = d["E7_MHz_S"] / t5[("E7 total", "2^3S")]
    p("## 1. Units")
    p(f"1 alpha^7 m = 2 R_inf c alpha^5 = {f(unit, 7)} MHz (PYP21 Table 6 constants);"
      f" PYP21 Table 5 ratio E7[MHz]/E7[alpha^7 m] for 2^3S = {f(unit_tab, 7)} MHz")
    p(f"1 alpha^8 m = alpha x (1 alpha^7 m) = {f(unit * alpha * 1000, 4)} kHz")

    # 2. The gap.
    gap = d["E_I_exp"] - d["E_I_th"]
    u_exp = math.sqrt(float(d["u_exp_stat"]) ** 2 + float(d["u_exp_sys"]) ** 2)
    u_quad = math.sqrt(float(d["u_th"]) ** 2 + u_exp**2)
    u_lin = float(d["u_th"]) + u_exp
    gap7 = gap / unit
    p("\n## 2. The gap")
    p(f"E_I(exp) - E_I(theory) = {f(gap)} MHz; u(theory) = {f(d['u_th'], 3)}, u(exp) = {u_exp:.4f} (stat and sys in quadrature);"
      f" combined {u_quad:.4f} (quadrature) or {u_lin:.4f} (linear)")
    p(f"Gap in units of alpha^7 m: {f(gap7, 3)} +- {u_quad / float(unit):.3f}. "
      f"The theoretical 2^3S level must move DOWN by this amount: dE(2^3S) = {f(-gap7, 3)} alpha^7 m")
    p(f"Gap in units of alpha^8 m: {float(gap / (unit * alpha)):.0f}")
    p(f"Gap / theory uncertainty = {float(gap / d['u_th']):.2f}")

    # 3. Gap as a fraction of each alpha^7 term.
    p("\n## 3. Gap as a fraction of each published alpha^7 term (PYP21 Table 5, units alpha^7 m)")
    p("| Term | He 2^3S | He+ 1s | He-He+ (alpha^7 m) | He-He+ (MHz) | gap/|He| | gap/|He-He+| |")
    p("|---|---|---|---|---|---|---|")
    for label, _ in TERMS:
        he, hp = t5[(label, "2^3S")], t5[(label, "He+(1S)")]
        diff = he - hp
        fr_he = f"{100 * float(gap7 / abs(he)):.2f}%"
        fr_d = f"{100 * float(gap7 / abs(diff)):.0f}%" if diff != 0 else "n/a"
        p(f"| {label} | {f(he, 3)} | {f(hp, 3)} | {f(diff, 3)} | {f(diff * unit, 3)} | {fr_he} | {fr_d} |")
    rec = load_yaml_records()
    parts = {n: lookup(rec, "PYP21", f"Table 1 (tab:1), row '$E_{{{n}}}$', column '2^3S'")[0] for n in ("L1", "L2", "L3")}
    p("E_L(2^3S) = E_L1 + E_L2 + E_L3 (PYP21 Table 1): "
      + ", ".join(f"{k} = {f(v, 4)} (gap = {100 * float(gap7 / abs(v)):.2f}%)" for k, v in parts.items())
      + f"; sum = {f(sum(parts.values()), 4)}")
    p(f"Check: alpha^7 contribution to the 2^3S ionization-energy level in Table 6 = {f(d['a7_S_MHz'], 3)} MHz;"
      f" sum of the He-He+ column x unit = {f((t5[('E7 total', '2^3S')] - t5[('E7 total', 'He+(1S)')]) * unit, 3)} MHz")

    # 4. alpha^8.
    p("\n## 4. Gap against the alpha^8 estimate (PYP21 Table 6, eq. ma8c)")
    p(f"alpha^8 estimate (level energy, MHz): 2^3S {f(d['a8_S'], 3)}({int(d['u_a8_S'] * 1000)}),"
      f" 2^3P {f(d['a8_P'], 3)}({int(d['u_a8_P'] * 1000)})")
    p(f"gap / |alpha^8(2^3S)| = {float(gap / abs(d['a8_S'])):.2f}; gap / u(alpha^8) = {float(gap / d['u_a8_S']):.2f}")
    need_S = d["a8_S"] - gap
    p(f"alpha^8(2^3S) needed to close the gap alone: {f(need_S, 3)} MHz (estimate x {float(need_S / d['a8_S']):.2f})")
    ratio_PS = d["a8_P"] / d["a8_S"]
    k = -gap / d["a8_S"]  # extra multiple of the estimate's own shape that moves 2^3S down by the gap
    shift_P = k * d["a8_P"]
    p(f"If the missing amount has the estimate's own S:P shape (ratio P/S = {f(ratio_PS, 3)}): 2^3S moves {f(-gap, 3)} MHz,"
      f" 2^3P moves {f(shift_P, 3)} MHz, so the 2^3S-2^3P interval changes by {f(shift_P + gap, 3)} MHz")
    # Contact-density change relative to He+(1s): <delta(r1)+delta(r2)> - Z^3/pi, with Z = 2.
    # Q_1 = <4 pi delta(r_1)>, so <delta(r1)+delta(r2)> = 2 Q_1/(4 pi). Floating point (pi).
    pi = F(math.pi)
    rho_S = 2 * d["Q1_S"] / (4 * pi) - 8 / pi
    rho_P = 2 * d["Q1_P"] / (4 * pi) - 8 / pi
    p(f"<delta(r1)+delta(r2)> - Z^3/pi (from PYP21 Table 4 Q_1; floating point): 2^3S {float(rho_S):+.5f}, 2^3P {float(rho_P):+.5f}")

    # 5. One term carries the whole gap: what would 2^3P do?
    p("\n## 5. If one alpha^7 term carried the whole 2^3S gap, what happens to 2^3P?")
    p("Model A: the error is a fixed fraction of the term's He value (same fraction for 2^3S and 2^3P).")
    p("Model B: the error is a fixed fraction of the term's He-He+ difference (its contribution to the ionization energy).")
    p("| Term | A: fraction | A: 2^3P shift (alpha^7 m) | A: change of 2^3S-2^3P (MHz) | B: fraction | B: 2^3P shift | B: change of 2^3S-2^3P (MHz) |")
    p("|---|---|---|---|---|---|---|")
    for label, _ in TERMS:
        hs, hpp, hp = t5[(label, "2^3S")], t5[(label, "2^3P")], t5[(label, "He+(1S)")]
        epsA = -gap7 / hs
        shA = epsA * hpp
        dA = (shA - (-gap7)) * unit
        ds, dp = hs - hp, hpp - hp
        if ds != 0:
            epsB = -gap7 / ds
            shB = epsB * dp
            dB = (shB - (-gap7)) * unit
            b = f"{100 * float(epsB):+.1f}% | {f(shB, 2)} | {f(dB, 3)}"
        else:
            b = "n/a | n/a | n/a"
        p(f"| {label} | {100 * float(epsA):+.2f}% | {f(shA, 2)} | {f(dA, 3)} | {b} |")
    p(f"Observed constraint: theory - experiment for 2^3P-2^3S = {f(q('d_2P_2S'), 3)}({int(q('u_2P_2S') * 1000)}) MHz (PYP21 Table 7).")

    # 6. Other measured offsets, in alpha^7 m (levels must move down by these amounts).
    p("\n## 6. Offsets of other levels and transitions (quoted, unchecked)")
    for name, unc, what in [("d_2S_3D1", "u_2S_3D1", "2^3S-3^3D_1: 2^3S lower than theory by"),
                            ("d_2P0_3D1", "u_2P0_3D1", "2^3P_0-3^3D_1: 2^3P_0 lower than theory by")]:
        p(f"{what} {f(-q(name), 3)}({int(q(unc) * 1000)}) MHz = {f(-q(name) / unit, 2)} alpha^7 m (if the 3^3D_1 theory is right)")
    # 2^3P ionization energy: experiment = E_I(2^3S, C25) - nu(2^3S-2^3P, Zheng 2017); theory = PYP21 Table 6.
    tot_P, u_tot_P = lookup(load_yaml_records(), "PYP21", "Table 6 (tab:5), row 'Total' in the 2^3P block, column 'Sum'")
    EI_P_exp = d["E_I_exp"] - q("nu_2P_2S_exp")
    u_EI_P_exp = math.sqrt(u_exp**2 + float(q("u_nu_2P_2S_exp")) ** 2)
    dP = -tot_P - EI_P_exp
    u_dP = math.sqrt(float(u_tot_P) ** 2 + u_EI_P_exp**2)
    p(f"2^3P ionization energy: theory {f(-tot_P, 3)}({int(u_tot_P * 1000)}) - experiment {f(EI_P_exp, 4)}({u_EI_P_exp * 1e4:.0f})"
      f" = {f(dP, 3)}({u_dP * 1000:.0f}) MHz = {float(dP / u_dP):.0f} x its uncertainty; = {f(dP / unit, 2)} alpha^7 m")
    # 3^3D_1 ionization energy from two chains of measurements. The 2^3S and 2^3P theory cancel
    # exactly in each chain, so only the 3^3D_1 theory (u = 23 kHz) and the experiments remain.
    c1 = (-gap) - q("d_2S_3D1")  # [E_I(2S) - nu(2S-3D1)]_th - [..]_exp
    u1 = math.sqrt(u_exp**2 + float(q("u_nu_2S_3D1_exp")) ** 2 + float(q("u_EI_3D1_th")) ** 2)
    c2 = (-gap) - q("d_2P_2S") - q("d_2P0_3D1")  # [E_I(2S) - nu(2S-2P) - nu(2P0-3D1)]_th - [..]_exp
    u2 = math.sqrt(u_exp**2 + float(q("u_nu_2P_2S_exp")) ** 2 + float(q("u_nu_2P0_3D1_exp")) ** 2 + float(q("u_EI_3D1_th")) ** 2)
    p(f"3^3D_1 ionization energy, theory - experiment: via 2^3S-3^3D_1: {f(c1 * 1000, 0)}({u1 * 1000:.0f}) kHz;"
      f" via 2^3S-2^3P and 2^3P_0-3^3D_1: {f(c2 * 1000, 0)}({u2 * 1000:.0f}) kHz"
      f" (fine-structure theory, kHz-level, neglected)")
    dmu = q("mu_He3_kHz") - q("mu_He4_kHz")
    u_dmu = math.sqrt(float(q("exp_He4_kHz_unc")) ** 2 + float(q("exp_He3_kHz_unc")) ** 2)
    p(f"Isotopes: offset(3He) - offset(4He) = {float(dmu):+.0f} kHz; experimental part of its uncertainty {u_dmu:.1f} kHz"
      f" (theory uncertainties are mostly common to both isotopes; judgment)")
    p(f"An error proportional to m/M would differ between the isotopes by a factor M(4He)/M(3He) ~ 4/3,"
      f" i.e. by about {float(gap * 1000 / 3):.0f} kHz")

    # 7. Conversion to the He-like-ion comparison (YPP23 eq. ma7nlogNRQED).
    p("\n## 7. Size of a 1/Z^1 error that would explain the gap (YPP23 eq. ma7nlog units)")
    p("G is in units of m alpha^2 (Z alpha)^5 = alpha^7 m Z^5, so at Z = 2 a shift dG of the 1/Z^1 coefficient moves the level by 32 dG alpha^7 m.")
    p(f"Gap carried entirely by the 1/Z^1 coefficient: dG = {f(-gap7 / 32, 4)} for 2^3S;"
      f" for 2^3P_0 (from the 3^3D_1 offset): dG = {f(q('d_2P0_3D1') / unit / 32, 4)}")
    p(f"Ratio <1/r_12>(2^3P)/<1/r_12>(2^3S) (PYP21 Table 4 Q_7): {float(d['Q7_P'] / d['Q7_S']):.4f}")

    # 8. The 1/Z structure of E^(7) at Z = 2, from YPP23 Table 2 (eq. 18:
    #    E^(7,i) = Z^6 (c0 + c1/Z + c2/Z^2 + ...), E^(7) = sum_i E^(7,i) ln^i[(Z alpha)^-2]).
    #    The 1/Z^0 part (c0) is hydrogenic and was checked by YPP23 against A_6i; the rest is the
    #    two-electron part. Floating point (logarithm).
    p("\n## 8. Two-electron part of E^(7) at Z = 2 (YPP23 Table 2; floating point)")
    t2 = ypp23_table2()
    L = math.log(float((2 * alpha) ** -2))
    p(f"L = ln[(Z alpha)^-2] at Z = 2: {L:.6f}")
    p("| State | E^(7) total | hydrogenic part Z^6 c0 | two-electron part | of which Z^5 c1 | rest (c2 and higher) | gap / two-electron part |")
    p("|---|---|---|---|---|---|---|")
    for st, cols in (("2^3S", ("2^3S", "2^3S", "2^3S")), ("2^3P_0", ("2^3P", "2^3P_0", "2^3P_0")),
                     ("2^3P_2", ("2^3P", "2^3P_2", "2^3P_2"))):
        def series(row):
            return sum(t2[(row, f"{cols[2 - i]} E(7,{i})/Z^6")] * L**i for i in (2, 1, 0))
        tot = 64 * series("Z = 2")
        hyd = 64 * series("c_0")
        c1p = 32 * series("c_1")
        two = tot - hyd
        p(f"| {st} | {tot:.3f} | {hyd:.3f} | {two:.3f} | {c1p:.3f} | {two - c1p:.3f} | {100 * float(gap7) / abs(two):.0f}% |")
    p(f"(The 2^3S total should reproduce PYP21 Table 5, {f(t5[('E7 total', '2^3S')], 3)}.)")
    return "\n".join(lines), {"unit": unit, "gap": gap, "gap7": gap7}


def ypp23_table2():
    """YPP23 Table 2 values (S5 transcription, helium/allorder-crosscheck/data), keyed by (row, column)."""
    import csv
    path = ROOT / "helium" / "allorder-crosscheck" / "data" / "YPP23_table2_malpha7_coefficients.csv"
    with open(path, newline="", encoding="utf-8") as fh:
        return {(r["row"], r["column"]): float(r["value"]) for r in csv.DictReader(fh)}


if __name__ == "__main__":
    text, _ = report()
    print(text)
