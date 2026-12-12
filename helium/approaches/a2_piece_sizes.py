"""Sizes of published pieces of E^(7), for task A2 ("Map of the alpha^7 derivation's weak points").

Setup-phase planning work (helium/TASKS.md, A2). Arithmetic on published numbers only:
published formula coefficients times published expectation values. It computes no QED
correction of ours. It does NOT add the pieces up, re-assemble any entry of PYP21 Table 5,
or compare anything with Table 5: that re-assembly is proposed as check C0 in
A2_audit_map.md and is left for a human to classify (setup or milestone work).

What it prints, for 2^3S and 2^3P (units alpha^7 m):
  1. L = ln(alpha^-2 / 2), the logarithm that multiplies many coefficients.
  2. Each operator term of the first-order photon-exchange formula E_exch (PYP21, the
     unlabelled equation after "The final expression for the photon-exchange contribution
     is"), with its ln(alpha^-2/2) part shown separately.
  3. The second-order pieces: E_exch^sec, the H_R' x H_R pieces of E_SE^sec and E_VP^sec,
     and the printed spin-dependent rows of PYP21 Tables 2 and 3.
  4. The ln^2 term of E_SE and the terms with the conditionally convergent operator Q_51.
  5. For each piece X: the 2^3P/2^3S ratio, and the fraction of X that would have to be
     wrong to move 2^3S by the gap (-3.505 alpha^7 m). A1's fingerprint needs a shift of
     -3.505 (2^3S) and about -3.65 (2^3P) alpha^7 m, i.e. a P/S ratio near 1.04 (F3 allows
     roughly 0.75 to 1.33). An error proportional to X has P/S ratio X_P/X_S.
  6. The shifts made by the YPP18 erratum (arXiv v2 -> v3).

Inputs:
  * helium/targets/reference_values.yaml (claim T-002, transcription-checked in S4):
    PYP21 Tables 2, 3 and 4, looked up by their 'location' field.
  * The formula coefficients below (COEF_EXCH and the constants in pieces()), read in
    task A2 from the arXiv LaTeX source of PYP21 (arXiv:2103.01037v2, file hea7lamb_v2.tex).
    Single readings, not blind-checked.
  * YPP18_ERRATUM: single readings from the arXiv LaTeX sources of YPP18 v2 and v3.

Run from the repository root:  python helium/approaches/a2_piece_sizes.py
Its output is committed as a2_piece_sizes_output.txt and quoted in A2_audit_map.md.
"""

from fractions import Fraction as F
import importlib.util
import pathlib

import mpmath as mp

mp.mp.dps = 30

ROOT = pathlib.Path(__file__).resolve().parents[2]
A1_SCRIPT = ROOT / "helium" / "approaches" / "a1_gap_arithmetic.py"
Z = 2


def _a1():
    spec = importlib.util.spec_from_file_location("a1_gap_arithmetic", A1_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


A1 = _a1()

# PYP21 (arXiv:2103.01037v2), E_exch formula, hea7lamb_v2.tex lines 245-258:
# E_exch = (1/pi) * sum_k Z^z_k * (a_k + b_k ln2 + c_k L) * Q_k  +  E_exch^sec,  L = ln(alpha^-2/2).
# (operator, Z power z_k, a_k, b_k, c_k). Single readings made in task A2.
COEF_EXCH = [
    ("Q_3", 1, F(-772, 675), F(22, 45), F(-22, 45)),
    ("Q_6T", 0, F(7937, 2700), F(-9, 10), F(-19, 90)),
    ("Q_10", 0, F(-617, 1800), F(-8, 15), F(-4, 15)),
    ("Q_18", 1, F(841, 1800), F(2, 3), F(2, 15)),
    ("Q_25", 0, F(31, 240), F(0), F(0)),
    ("Q_52", 1, F(44, 45), F(0), F(0)),
    ("Q_54", 0, F(8, 15), F(0), F(0)),
    ("Q_55", 0, F(-33, 10), F(0), F(0)),
    ("Q_58", 1, F(-4, 15), F(0), F(0)),
    ("Q_60", 0, F(-7, 10), F(0), F(0)),
    ("Q_61", 0, F(7, 24), F(0), F(0)),
    ("Q_62", 1, F(14, 225), F(1, 15), F(-1, 15)),
    ("Q_63", 1, F(2, 15), F(0), F(0)),
]

# Row labels of PYP21 Table 4 (oprsQ1) as stored in reference_values.yaml.
Q_ROWS = {
    "Q_1": "$Q_1 $ $4 \\pi \\delta^3 (r_1)$",
    "Q_3": "$Q_3 $ $4 \\pi \\delta^3(r_1)/r_2$",
    "Q_6T": "$Q_{6T} $ $4 \\pi\\,\\vec{p}\\,\\delta^3(r)\\,\\vec{p} $",
    "Q_7": "$Q_7 $ $1/r$",
    "Q_9": "$Q_9 $ $1/r^3$",
    "Q_10": "$Q_{10}$ $1/r^4$",
    "Q_18": "$Q_{18}$ $(\\vec{r}_1\\cdot\\vec r)/(r_1^3 r^3)$",
    "Q_25": "$Q_{25}$ $P^i\\, (3 r^i r^j-\\delta^{ij} r^2)/r^5\\, P^j$",
    "Q_51": "$Q_{51} $ $4 \\pi\\,\\vec p_1\\,\\delta^3(r_1)\\,\\vec p_1 $",
    "Q_52": "$Q_{52} $ $4 \\pi \\delta^3(r_1)/r_2\\,(\\ln r_2+\\gamma)$",
    "Q_53": "$Q_{53} $ $1/r_1$",
    "Q_54": "$Q_{54}$ $1/r^4 (\\ln r+\\gamma)$",
    "Q_55": "$Q_{55}$ $1/r^5$",
    "Q_58": "$Q_{58}$ $(\\vec{r}_1\\cdot\\vec r)/(r_1^3 r^3)(\\ln r+\\gamma)$",
    "Q_59": "$Q_{59}$ $1/(r_1 r^3)$",
    "Q_60": "$Q_{60}$ $\\vec p\\,/r^3\\, \\vec p$",
    "Q_61": "$Q_{61}$ $\\vec P\\,/r^3\\, \\vec P$",
    "Q_62": "$Q_{62}$ $r^i r^j(\\delta^{ij}r_1^2-3r_1^i r_1^j)/(r_1^5 r^3)$",
    "Q_63": "$Q_{63}$ $r^i r^j(\\delta^{ij}r_1^2-3r_1^i r_1^j)/(r_1^5 r^3) (\\ln r+\\gamma)$",
}

# Rows of PYP21 Tables 2 (tab:sec:2S1) and 3 (tab:sec:2P1) as stored in reference_values.yaml:
# matched by a distinctive substring of the location, and the column.
SEC_HR = "H_R' \\big| n^3\\!"           # sum' <|H_R'|n><n|H_R|>/(E0-En)
SEC_EXCH = "H_\\textrm{exch}^{(5)}"      # sum' <|H_exch^(5)|n><n|H_R|>/(E0-En)

# YPP18 erratum: arXiv:1808.00806 v2 (published version, bethe_rel9_published.tex) against
# v3 (posted after the erratum Phys. Rev. A 103, 029901 (2021), bethe_rel_v4.tex), Table 1
# (label tab:1), 2^3P column, and the text value for the 2^3S-2^3P transition. Single readings.
YPP18_ERRATUM = {
    "D3_P": (F("1121.17671734"), F("1121.20287092")),
    "EL3_P": (F("-1045.214"), F("-1045.271")),
    "EL_transition_MHz": (F("-4.9743"), F("-4.9665")),
}

# A1 fingerprint (claim P-001 (a), (b)): theory - experiment, MHz.
GAP_S_MHZ = F("0.4772")   # 2^3S, from T-001 and T-003
GAP_P_MHZ = F("0.497")    # 2^3P, A1 F2 (PYP21 Tables 6, 7; C25)


# PYP20 (arXiv:2004.12728v2) eq:H7exch, lines 1932-1933 (single reading, task A2): the three-body term
#   (88/45) Z delta^3(r_1) (1/r) (-193/165 + ln(2 lambda) + ln alpha + gamma + ln r) + (1<->2).
PYP20_DELTA_TERM = {"coef": F(88, 45), "const": F(-193, 165)}


def exch_delta_term_consistency():
    """Map PYP20's (88/45) Z delta^3(r_1)/r term onto PYP21's Z Q_3 and Z Q_52 coefficients.

    Exact bookkeeping, no numbers: Q_3 = <4 pi delta^3(r_1)/r_2>, and delta^3(r_1)/r = delta^3(r_1)/r_2.
    Both electrons give 2 x (88/45) Z <delta^3(r_1)/r> = (44/45) Z Q_3 / pi. With lambda -> 1 (PYP21r:
    the lambda dependence cancels against E_L), ln(2 lambda) -> ln 2, and
    ln alpha = -(1/2) [ln(alpha^-2/2) + ln 2]. Returns PYP21's (constant, ln 2, L, Q_52) coefficients
    of Z Q_3 / pi implied by PYP20, for comparison with COEF_EXCH.
    """
    c = 2 * PYP20_DELTA_TERM["coef"] / 4          # coefficient of Z Q_3 / pi
    const = c * PYP20_DELTA_TERM["const"]
    ln2 = c * 1 - c / 2                            # from ln(2 lambda) and from ln alpha
    L = -c / 2                                     # from ln alpha
    q52 = c                                        # from gamma + ln r
    return const, ln2, L, q52


def records():
    return A1.load_yaml_records()


def q_value(recs, name, state):
    loc = f"Table 4 (oprsQ1), row '{Q_ROWS[name]}', column '{state}'"
    return A1.lookup(recs, "PYP21", loc)[0]


def sec_value(recs, table, needle, state):
    hits = [r for r in recs if r["key"] == "PYP21" and r.get("location", "").startswith(f"Table {table} ")
            and needle in r["location"] and r["location"].endswith(f"column '{state}'")]
    if len(hits) != 1:
        raise KeyError(f"Table {table}, {needle!r}, {state}: {len(hits)} matches")
    return F(hits[0]["value"])


def sec_rows(recs, table, state):
    """All printed rows of a second-order table, in file order: (location, value)."""
    return [(r["location"], F(r["value"])) for r in recs if r["key"] == "PYP21"
            and r.get("location", "").startswith(f"Table {table} ") and r["location"].endswith(f"column '{state}'")]


def constants():
    inv_alpha = A1.q("inv_alpha")
    L = 2 * mp.log(mp.mpf(inv_alpha.numerator) / inv_alpha.denominator) - mp.log(2)
    u = 2 * A1.q("Rinf_c_Hz") / inv_alpha**5 / 10**6  # MHz per alpha^7 m (exact rational)
    return L, mp.mpf(u.numerator) / u.denominator


def pieces():
    """Published pieces of E^(7), in alpha^7 m, for 2^3S and 2^3P. Returns {name: {state: mpf}}."""
    recs = records()
    L, _ = constants()
    pi, ln2 = mp.pi, mp.log(2)
    out = {}
    states = {"2^3S": (2, "2^3S"), "2^3P": (3, "2^3P")}
    for st, (tab, col) in states.items():
        Q = {name: mp.mpf(q_value(recs, name, col).numerator) / q_value(recs, name, col).denominator
             for name in Q_ROWS}
        for name, zpow, a, b, c in COEF_EXCH:
            zf = Z**zpow
            fin = (mp.mpf(a.numerator) / a.denominator + mp.mpf(b.numerator) / b.denominator * ln2) * zf * Q[name] / pi
            log = mp.mpf(c.numerator) / c.denominator * L * zf * Q[name] / pi
            out.setdefault(f"exch1 {name} (constant)", {})[st] = fin
            out.setdefault(f"exch1 {name} (ln part)", {})[st] = log
        for term in ("E_{L1}", "E_{L2}", "E_{L3}"):
            v = A1.lookup(recs, "PYP21", f"Table 1 (tab:1), row '${term}$', column '{col}'")[0]
            out.setdefault(f"EL {term.replace('{', '').replace('}', '')} (PYP21 Table 1)", {})[st] = (
                mp.mpf(v.numerator) / v.denominator)
        t_hr = sec_value(recs, tab, SEC_HR, col)
        t_ex = sec_value(recs, tab, SEC_EXCH, col)
        t_hr, t_ex = (mp.mpf(x.numerator) / x.denominator for x in (t_hr, t_ex))
        out.setdefault("exch2 2<H5exch G' H_R>", {})[st] = 2 * t_ex
        out.setdefault("exch2 (7/6pi)[Q9(ZQ53-Q7)+Q10-ZQ59]", {})[st] = (
            mp.mpf(7) / (6 * pi) * (Q["Q_9"] * (Z * Q["Q_53"] - Q["Q_7"]) + Q["Q_10"] - Z * Q["Q_59"]))
        out.setdefault("SE2 (1/pi)(5/9+2L/3)<H_R' G' H_R>", {})[st] = (mp.mpf(5) / 9 + 2 * L / 3) * t_hr / pi
        out.setdefault("VP2 -(2/15pi)<H_R' G' H_R>", {})[st] = -2 * t_hr / (15 * pi)
        spin = [v for loc, v in sec_rows(recs, tab, col) if SEC_HR not in loc and SEC_EXCH not in loc]
        out.setdefault("SE2 spin-dependent rows (sum as printed)", {})[st] = sum(
            mp.mpf(v.numerator) / v.denominator for v in spin)
        out.setdefault("SE1 ln^2 term -(1/2)L^2 Z^3 Q1/pi", {})[st] = -L**2 * Z**3 * Q["Q_1"] / (2 * pi)
        out.setdefault("SE1 Q51 terms (779/3600 + 11L/30) Z Q51/pi", {})[st] = (
            (mp.mpf(779) / 3600 + 11 * L / 30) * Z * Q["Q_51"] / pi)
        out.setdefault("VP1 Q51 term -(13/210) Z Q51/pi", {})[st] = -mp.mpf(13) / 210 * Z * Q["Q_51"] / pi
        out.setdefault("VP1 e-e term (52/63) Q6T/(4pi)", {})[st] = mp.mpf(52) / 63 * Q["Q_6T"] / (4 * pi)
    return out


def ee_vp_coefficient():
    """PYP21r's e-e vacuum-polarization coefficient of p delta^3(r) p (atomic units, lines 2233-2275):
    H_L1 = 4/35 and H_L2 = (4/15)(8/3), each written with a (1<->2) term. Returns (as printed,
    with each (1<->2) doubling removed). Whether the doubling is right is a physics question (A2, VP3)."""
    printed = F(4, 35) + F(4, 15) * F(8, 3)
    return printed, printed / 2


# Operators in PYP21 Table 4 that act on one electron only (functions of r_1 and p_1).
ONE_ELECTRON = {"Q_1", "Q_11", "Q_22", "Q_51", "Q_53", "Q_56", "Q_57"}


def operator_ratios():
    """{Q name: (2^3S value, 2^3P value, one-electron flag)} for every row of PYP21 Table 4."""
    import re
    out = {}
    for r in records():
        loc = r.get("location", "")
        m = re.match(r"Table 4 \(oprsQ1\), row '\$Q_\{?(\w+)\}? *\$.*', column '(2\^3[SP])'$", loc)
        if r["key"] != "PYP21" or not m:
            continue
        name = "Q_" + m.group(1)
        v = F(r["value"])
        s, pp, _ = out.get(name, (None, None, None))
        if m.group(2) == "2^3S":
            s = v
        else:
            pp = v
        out[name] = (s, pp, name in ONE_ELECTRON)
    return {k: (mp.mpf(a.numerator) / a.denominator, mp.mpf(b.numerator) / b.denominator, e)
            for k, (a, b, e) in out.items()}


def report():
    L, unit = constants()
    gap_s = (mp.mpf(GAP_S_MHZ.numerator) / GAP_S_MHZ.denominator) / unit
    gap_p = (mp.mpf(GAP_P_MHZ.numerator) / GAP_P_MHZ.denominator) / unit
    lines = []
    p = lines.append
    p("A2: sizes of published pieces of E^(7) (alpha^7 m). Arithmetic on published numbers;")
    p("the pieces are not summed and not compared with PYP21 Table 5.")
    p("")
    p(f"L = ln(alpha^-2/2) = {mp.nstr(L, 10)}   (1/alpha = {A1.q('inv_alpha')}, PYP21 Table 6 caption)")
    p(f"1 alpha^7 m = {mp.nstr(unit, 8)} MHz")
    p(f"Fingerprint (A1, P-001): 2^3S needs {mp.nstr(-gap_s, 5)}, 2^3P about {mp.nstr(-gap_p, 5)} alpha^7 m;"
      f" P/S ratio {mp.nstr(gap_p / gap_s, 4)}")
    p("")
    p(f"{'piece':52s} {'2^3S':>11s} {'2^3P':>11s} {'P/S':>7s} {'gap/|S|':>9s}  S/P pattern")
    data = pieces()
    for name, v in data.items():
        s, pp = v["2^3S"], v["2^3P"]
        if s == 0 and pp == 0:
            continue  # no ln(alpha^-2/2) part for this operator
        ratio = pp / s if s != 0 else mp.inf
        frac = gap_s / abs(s) if s != 0 else mp.inf
        fits = "fits" if 0.75 <= ratio <= 1.33 else "no"
        p(f"{name:52s} {mp.nstr(s, 6):>11s} {mp.nstr(pp, 6):>11s} {mp.nstr(ratio, 3):>7s} "
          f"{(mp.nstr(100 * frac, 3) + '%'):>9s}  {fits}")
    p("")
    p("'gap/|S|': the fraction of the piece that would have to be wrong to move 2^3S by the gap.")
    p("'fits': an error proportional to the piece has 0.75 <= P/S <= 1.33 (A1 section 3, F3).")
    p("")
    recs = records()
    q3 = {st: q_value(recs, "Q_3", st) for st in ("2^3S", "2^3P")}
    q3 = {st: mp.mpf(v.numerator) / v.denominator for st, v in q3.items()}
    c_needed = -gap_s * mp.pi / (Z * q3["2^3S"])
    p(f"An extra term c * Z * Q_3 / pi moves 2^3S by the gap if c = {mp.nstr(c_needed, 5)};"
      f" it then moves 2^3P by {mp.nstr(c_needed * Z * q3['2^3P'] / mp.pi, 5)} alpha^7 m"
      f" (fingerprint: about {mp.nstr(-gap_p, 4)}).")
    p("")
    const, ln2c, Lc, q52 = exch_delta_term_consistency()
    coef = {name: (a, b, c) for name, _, a, b, c in COEF_EXCH}
    p("PYP20's (88/45) Z delta^3(r_1)/r term mapped onto PYP21's coefficients of Z Q_3/pi and Z Q_52/pi:")
    p(f"  constant {const} (PYP21: {coef['Q_3'][0]}), ln 2 {ln2c} (PYP21: {coef['Q_3'][1]}),"
      f" L {Lc} (PYP21: {coef['Q_3'][2]}), Q_52 {q52} (PYP21: {coef['Q_52'][0]})")
    p("  -> " + ("all four agree exactly" if (const, ln2c, Lc, q52) == (coef['Q_3'][0], coef['Q_3'][1],
               coef['Q_3'][2], coef['Q_52'][0]) else "MISMATCH"))
    p("")
    full, half = ee_vp_coefficient()
    q6t = {st: q_value(recs, "Q_6T", st) for st in ("2^3S", "2^3P")}
    shift = {st: -(mp.mpf((full - half).numerator) / (full - half).denominator) * mp.mpf(v.numerator)
             / v.denominator / (4 * mp.pi) for st, v in q6t.items()}
    p(f"PYP21r e-e vacuum polarization: 4/35 + (4/15)(8/3) = {full} (printed 52/63); without the two")
    p(f"(1<->2) doublings it would be {half}. That change moves 2^3S by {mp.nstr(shift['2^3S'], 3)} and"
      f" 2^3P by {mp.nstr(shift['2^3P'], 3)} alpha^7 m.")
    q1s, q51s = q_value(recs, "Q_1", "2^3S"), q_value(recs, "Q_51", "2^3S")
    p(f"Q_51 = 4pi p_1 delta^3(r_1) p_1 for 2^3S: printed {float(q51s)}. The naive cusp value")
    p(f"  Z^2 Q_1 = {float(Z**2 * q1s):.4f} is {float(Z**2 * q1s / q51s):.0f} times larger, so the printed value"
      " cannot contain the 1s cusp term.")
    p("  Judgment: this matches PYP21r's hydrogenic rule <p pi Z delta^d(r) p> = 0 for S states (line 2786).")
    p("")
    p("YPP18 erratum (arXiv v2 -> v3), 2^3P column of Table 1 only; 2^3S unchanged:")
    for key, (old, new) in YPP18_ERRATUM.items():
        p(f"  {key:20s} {float(old):>16.8f} -> {float(new):>16.8f}   change {float(new - old):+.8f}")
    d_el3 = YPP18_ERRATUM["EL3_P"][1] - YPP18_ERRATUM["EL3_P"][0]
    d_el3 = mp.mpf(d_el3.numerator) / d_el3.denominator
    p(f"  E_L3(2^3P) change in MHz: {mp.nstr(d_el3 * unit, 4)}  (= {mp.nstr(d_el3 * unit * 1000, 3)} kHz)")
    p("")
    p("P/S ratio of every operator in PYP21 Table 4 (oprsQ1), as printed. '1e' marks operators of one")
    p("electron only (they have a He+ counterpart, so an error in their coefficient would also act on")
    p("He+ unless it sits in the two-electron part); A1's fingerprint wants about 0.75-1.33 and no He+ part.")
    ratios = operator_ratios()
    for name, (s, pp, one_e) in ratios.items():
        tag = "1e" if one_e else "  "
        r = "  n/a" if s == 0 else mp.nstr(pp / s, 4)
        p(f"  {name:6s} {tag}  2^3S {mp.nstr(s, 7):>11s}  2^3P {mp.nstr(pp, 7):>11s}  P/S {r:>7s}")
    numbers = {"L": L, "unit": unit, "gap_s": gap_s, "gap_p": gap_p, "pieces": data, "ratios": ratios,
               "c_needed": c_needed}
    return "\n".join(lines), numbers


if __name__ == "__main__":
    print(report()[0])
