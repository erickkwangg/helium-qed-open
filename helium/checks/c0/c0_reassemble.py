"""Check C0: re-assemble PYP21 Table 5 from the printed formulas and the printed Tables 1-4.

Task C0 in helium/TASKS.md (`setup`; approved by the owner on 2026-12-13 as setup work because it
derives nothing new). It evaluates published formulas (transcribed in formulas.py, with their
source lines) with published numbers and compares the results with the published Table 5 of

  PYP21 = V. Patkos, V. A. Yerokhin, K. Pachucki, Phys. Rev. A 103, 042809 (2021),
          arXiv:2103.01037v2, Table 5 (label tab:ma7).

It computes no new QED correction. A match says only that the table follows from the printed
formulas and inputs; it says nothing about whether the physics is right.

Inputs
  * PYP21 Tables 1-5 from helium/targets/reference_values.yaml (claim T-002; transcription
    checked blind in S4).
  * Not printed in PYP21 Tables 1-4, needed by the formulas (EXTERNAL below, each with its
    source location): the nonrelativistic energy E_0 and the Breit correction E^(4) of each state,
    the constants alpha and R_inf c (PYP21 Table 6 caption), B_50, a_4 and beta (PYP21 text).

Method (rigor labels as in PREREGISTRATION.md section 2)
  * Every printed input x with d printed decimals is taken as the interval x +/- 0.5 * 10^-d:
    the set of unrounded values the authors could have used. The formulas are evaluated in
    python-flint ball arithmetic (arb, 200 bits), which gives a certified enclosure of every
    value the formula can take on those intervals.
  * "Reproduced" means the enclosure overlaps the printed Table 5 value +/- half a unit of its
    last digit. "Rounds to" means the value from the midpoints, rounded to the printed number
    of digits, equals the printed value. An entry that fails the first test is a mismatch;
    it is traced to its cause in REPORT.md.

Run from the repository root:  python helium/checks/c0/c0_reassemble.py
Its output is committed as helium/checks/c0/c0_reassemble_output.txt.
"""

from decimal import Decimal
import pathlib
import re
import sys

import sympy as sp
from flint import arb, ctx

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import formulas as fm  # noqa: E402

ctx.prec = 200
YAML = ROOT / "helium" / "targets" / "reference_values.yaml"
ZVAL = 2
STATES = ("2^3S", "2^3P")

# Numbers that PYP21 Tables 1-4 do not contain. (printed string, source)
EXTERNAL = {
    "E0": {
        "2^3S": ("-2.17522937823679130573897827820681125",
                 "Aznabaev, Bekbaev & Korobov, Phys. Rev. A 98, 012510 (2018), arXiv:1810.11288 "
                 "(file Helium_atom.tex), Table II (label energies), row 2^3S, N = 16000, line 259"),
        "2^3P": ("-2.13316419077928320514699276380",
                 "same, Table II, row 2^3P, N = 18000, line 265; printed -2.13316 41907 79283 20514 "
                 "69927 63806, the last two digits unconverged (N = 16000 gives ...63793), so cut "
                 "to 30 decimals here"),
    },
    "E4": {
        "2^3S": ("-2.164477972",
                 "Patkos, Yerokhin & Pachucki, Phys. Rev. A 94, 052508 (2016), arXiv:1610.04060v1 "
                 "(file herecoil.tex), Table II (label oprsQ2), row E^(4), line 1993"),
        "2^3P": ("-1.967358377", "same, column 2^3P"),
    },
    "inv_alpha": ("137.035999206", "PYP21 Table 6 (tab:5) caption, hea7lamb_v2.tex line 865"),
    "Rinf_c_Hz": ("3.2898419602508e15", "PYP21 Table 6 (tab:5) caption, line 864"),
    "B50": ("-21.55447", "PYP21 text after eq:QED2, line 414 (printed -21.554 47(13))"),
    "beta": ("27.25990948", "PYP21 text after the He+ formulas, line 686"),
}


# ------------------------------------------------------------------------------- inputs
def load_records(path=YAML):
    """Minimal reader for the flat records of reference_values.yaml (PyYAML is not pinned)."""
    records, cur = [], None
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r'\s+- key: "(.*)"$', line)
        if m:
            cur = {"key": m.group(1)}
            records.append(cur)
            continue
        m = re.match(r'\s+(\w+): "(.*)"$', line)
        if m and cur is not None:
            cur[m.group(1)] = m.group(2).replace("\\\\", "\\")
    return records


def half_ulp(value):
    """Half a unit of the last printed decimal of a value string such as '-0.030546'."""
    exp = Decimal(value).as_tuple().exponent
    return Decimal(1).scaleb(exp) / 2


def ball(value, rounded=True):
    """arb ball for a printed decimal string: midpoint exact, radius half an ulp (or 0)."""
    rad = half_ulp(value) if rounded else Decimal(0)
    return arb(value, str(rad)) if rad else arb(value)


def pyp21(records, table):
    return [r for r in records if r["key"] == "PYP21" and r["location"].startswith(f"Table {table} ")]


def load_inputs(records):
    """Return {state: {symbol name: printed string}} and the Table 5 printed values."""
    inp = {st: {} for st in STATES}
    for r in pyp21(records, 4):
        m = re.match(r"\$Q_\{?(\d+T?)\}?\s*\$", r["quantity"])
        inp[r["state"]]["Q" + m.group(1)] = r["value"]
    for r in pyp21(records, 1):
        name = {"$E_{L1}$": "EL1", "$E_{L2}$": "EL2", "$E_{L3}$": "EL3"}[r["quantity"]]
        inp[r["state"]][name] = r["value"]
    for table, st in ((2, "2^3S"), (3, "2^3P")):
        spin = []
        for r in pyp21(records, table):
            if "H_R' \\big|" in r["quantity"]:
                inp[st]["S_HR"] = r["value"]
            elif "H_\\textrm{exch}^{(5)}" in r["quantity"]:
                inp[st]["S_EX"] = r["value"]
            else:
                spin.append(r["value"])
                if "_D" in r["quantity"]:  # rows with the spin-spin operator Q_D (Q'_D = 2 Q_D)
                    inp[st].setdefault("spin_rows_D", []).append(r["value"])
        inp[st]["spin_rows"] = spin
    t5 = {}
    for r in pyp21(records, 5):
        row = re.search(r"row '(.*)', column", r["location"]).group(1)
        t5[(row, r["state"])] = r
    t6_alpha4 = {}
    for r in pyp21(records, 6):
        m = re.match(r"Table 6 \(tab:5\), row '\$\\alpha\^4\$' in the (2\^3[SP]) block, column '\(m/M\)\^0'", r["location"])
        if m:
            t6_alpha4[m.group(1)] = r["value"]
    return inp, t5, t6_alpha4


T5_ROWS = {  # our label -> Table 5 row label as stored in reference_values.yaml
    "E_L": "$E_L^{(7)}$",
    "E_SE": "$E^{(7)}_{\\rm SE}$",
    "E_VP": "$E^{(7)}_{\\rm VP}$",
    "E_rad2": "$E^{(7)}_{\\rm rad2}$",
    "E_rad3": "$E^{(7)}_{\\rm rad3}$",
    "E_exch": "$E^{(7)}_{\\rm exch}$",
    "E7": "$E^{(7)}$",
    "E7_MHz": "$E^{(7)}$\\,[MHz]",
    "He-He+_MHz": "${\\rm He} - {\\rm He}^+$\\,[MHz]",
}


# ------------------------------------------------------------------------------- evaluation
def to_arb(expr, env):
    """Evaluate a SymPy expression in arb ball arithmetic. env maps symbol names to arb balls."""
    if expr.is_Symbol:
        return env[expr.name]
    if expr.is_Integer:
        return arb(int(expr))
    if expr.is_Rational:
        return arb(int(expr.p)) / int(expr.q)
    if expr is sp.pi:
        return arb.pi()
    if expr is sp.EulerGamma:
        return arb.const_euler()
    if expr.is_Add:
        out = arb(0)
        for a in expr.args:
            out += to_arb(a, env)
        return out
    if expr.is_Mul:
        out = arb(1)
        for a in expr.args:
            out *= to_arb(a, env)
        return out
    if expr.is_Pow:
        base, ex = expr.args
        if not ex.is_Integer:
            raise ValueError(f"non-integer power in {expr}")
        b = to_arb(base, env)
        n = int(ex)
        return b**n if n >= 0 else arb(1) / b**(-n)
    if isinstance(expr, sp.log):
        return to_arb(expr.args[0], env).log()
    if isinstance(expr, sp.zeta):
        return arb(int(expr.args[0])).zeta()
    raise ValueError(f"cannot evaluate {expr!r}")


def constants(rounded):
    inv_alpha = ball(EXTERNAL["inv_alpha"][0], rounded)
    alpha = arb(1) / inv_alpha
    return {
        "alpha": alpha,
        "L": (inv_alpha**2 / 2).log(),          # ln(alpha^-2 / 2)
        "La": (inv_alpha**2).log(),             # ln(alpha^-2)
        "lnZa": (arb(ZVAL) * alpha).log(),      # ln(Z alpha)
        "lnLam": (alpha**2).log(),              # He+ formulas: Lambda -> alpha^2 (PYP21 line 689)
        "B50": ball(EXTERNAL["B50"][0], rounded),
        "beta": ball(EXTERNAL["beta"][0], rounded),
        "a4": arb("0.5").polylog(4),            # a_4 = sum 1/(2^n n^4) = Li_4(1/2), exact
        "Z": arb(ZVAL),
        # one alpha^7 m in MHz: 2 R_inf c alpha^5
        "unit_MHz": 2 * ball(EXTERNAL["Rinf_c_Hz"][0].replace("e15", ""), rounded) * arb(10)**9 * alpha**5,
    }


def state_env(inp, st, rounded):
    env = constants(rounded)
    for k, v in inp[st].items():
        if k.startswith("Q") or k in ("S_HR", "S_EX"):
            env[k] = ball(v, rounded)
    spin = arb(0)
    for v in inp[st]["spin_rows"]:
        spin += ball(v, rounded)
    env["S_SPIN"] = spin
    env["E0"] = ball(EXTERNAL["E0"][st][0], rounded)
    env["E4"] = ball(EXTERNAL["E4"][st][0], rounded)
    return env


def ev(expr, env):
    return to_arb(sp.sympify(expr), env)


def evaluate_state(inp, st, rounded=True, variant=None, spin_factor=1):
    """Every Table 5 entry of a helium state, from the formulas. variant: alternative readings.
    spin_factor: how many times the printed spin-dependent rows of Tables 2-3 enter E_SE^sec."""
    env = state_env(inp, st, rounded)
    env["S_SPIN"] = env["S_SPIN"] * spin_factor
    if variant == "D_rows_twice":  # only the Q_D rows counted twice
        for v in inp[st]["spin_rows_D"]:
            env["S_SPIN"] += ball(v, rounded)
    e = {}
    e["E_L"] = sum((ball(inp[st][k], rounded) for k in ("EL1", "EL2", "EL3")), arb(0))
    e["E_SE"] = ev(fm.SE_FIRST, env) + ev(fm.SE_SEC, env)
    e["E_VP"] = ev(fm.VP_FIRST, env) + ev(fm.VP_SEC, env)
    e["E_rad2"] = ev(fm.RAD2, env)
    e["E_rad3"] = ev(fm.RAD3, env)
    sec = fm.EXCH_SEC_READING_B if variant == "exch_reading_B" else fm.EXCH_SEC
    e["E_exch"] = ev(fm.EXCH_FIRST, env) + ev(sec, env)
    e["E7"] = sum((e[k] for k in ("E_L", "E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch")), arb(0))
    e["E7_MHz"] = e["E7"] * env["unit_MHz"]
    e["_env"] = env
    return e


def evaluate_heplus(rounded=True, corrected=False, variant=None):
    """He+ (1S) column. corrected=False: formulas as printed (beta = +27.25990948; PYP21r line 2215
    without 1/pi). corrected=True: beta = -27.25990948 and line 2215 times 1/pi (see REPORT.md)."""
    env = constants(rounded)
    env["Q1"] = to_arb(fm.Q1_HEPLUS.subs(fm.Z, ZVAL), env)
    beta_neg = corrected if variant not in ("beta_only", "vp_only") else variant == "beta_only"
    vp_pi = corrected if variant not in ("beta_only", "vp_only") else variant == "vp_only"
    e = {}
    e["E_L"] = ev(fm.HEP_L, dict(env, beta=-env["beta"]) if beta_neg else env)
    e["E_SE"] = ev(fm.HEP_SE, env)
    e["E_VP"] = ev(fm.HEP_VP if vp_pi else fm.HEP_VP_READING_B, env)
    e["E_rad2"] = ev(fm.RAD2, env)
    e["E_rad3"] = ev(fm.RAD3, env)
    e["E_exch"] = arb(0)
    e["E7"] = sum((e[k] for k in ("E_L", "E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch")), arb(0))
    e["E7_MHz"] = e["E7"] * env["unit_MHz"]
    e["_env"] = env
    return e


# ------------------------------------------------------------------------------- comparison
def compare(ours_ball, ours_mid, printed):
    """(reproduced, rounds_to, truncation): overlap of the enclosure with printed +/- half ulp;
    the midpoint value rounded to the printed digits; overlap with the values that truncate
    (cut toward zero) to the printed digits."""
    p = ball(printed)
    reproduced = ours_ball.overlaps(p)
    mid = Decimal(ours_mid.mid().str(30, radius=False))
    rounds_to = mid.quantize(Decimal(printed)) == Decimal(printed)
    ulp = 2 * half_ulp(printed)
    pv = Decimal(printed)
    if pv > 0:
        lo, hi = pv, pv + ulp
    elif pv < 0:
        lo, hi = pv - ulp, pv
    else:
        lo, hi = -ulp, ulp
    trunc_ball = arb(str((lo + hi) / 2), str((hi - lo) / 2))
    truncation = ours_ball.overlaps(trunc_ball)
    return reproduced, rounds_to, truncation


def fmt(x, n=6):
    return x.mid().str(n + 6, radius=False)


def run():
    records = load_records()
    inp, t5, t6_alpha4 = load_inputs(records)
    out = []
    w = out.append
    w("Check C0: PYP21 Table 5 re-assembled from the printed formulas and Tables 1-4")
    w("(helium/checks/c0/c0_reassemble.py; arb ball arithmetic, 200 bits; units alpha^7 m unless MHz)")
    w("")
    w("Inputs not in PYP21 Tables 1-4:")
    for key in ("E0", "E4"):
        for st in STATES:
            w(f"  {key} {st} = {EXTERNAL[key][st][0]}   [{EXTERNAL[key][st][1]}]")
    for key in ("inv_alpha", "Rinf_c_Hz", "B50", "beta"):
        w(f"  {key} = {EXTERNAL[key][0]}   [{EXTERNAL[key][1]}]")
    w("")

    # Consistency of the external inputs with PYP21 itself.
    w("Consistency of the external inputs with PYP21's own numbers:")
    c = constants(False)
    unit_a4 = 2 * arb("3.2898419602508") * arb(10)**9 * c["alpha"]**2  # alpha^4 m in MHz
    for st in STATES:
        env = state_env(inp, st, False)
        virial = -ZVAL * env["Q53"] + env["Q7"] / 2
        w(f"  {st}: E0 (Aznabaev 2018) = {fmt(env['E0'], 10)};  virial -Z Q53 + Q7/2 from Table 4 = {fmt(virial, 8)}"
          f"  (difference {fmt(env['E0'] - virial, 2)}; Table 4 rounding allows {Z_half_ulp_virial()})")
        e4_t6 = arb(-ZVAL**4) / 8 + arb(t6_alpha4[st]) / unit_a4
        w(f"  {st}: E4 (PYP16 Table II) = {EXTERNAL['E4'][st][0]};  from PYP21 Table 6 alpha^4 (m/M)^0 "
          f"{t6_alpha4[st]} MHz: -Z^4/8 + E/(2 R c alpha^2) = {fmt(e4_t6, 10)}  (difference {fmt(env['E4'] - e4_t6, 2)})")
    w("")

    passes = {}
    for name, corrected, spin in (("printed", False, 1), ("corrected", True, 1), ("spin2", True, 2)):
        res = {st: (evaluate_state(inp, st, True, spin_factor=spin), evaluate_state(inp, st, False, spin_factor=spin))
               for st in STATES}
        res["He+(1S)"] = (evaluate_heplus(True, corrected), evaluate_heplus(False, corrected))
        passes[name] = res

    def table(res, title):
        w(title)
        w("  Columns: entry | state | ours (midpoints of the printed inputs) | enclosure radius from input")
        w("  rounding | printed Table 5 | ours - printed | reproduced (overlap) | rounds to the printed digits |")
        w("  consistent with truncation (cutting toward zero) to the printed digits")
        rows = []
        for label in ("E_L", "E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch", "E7", "E7_MHz", "He-He+_MHz"):
            for st in ("2^3S", "2^3P", "He+(1S)"):
                if label == "He-He+_MHz":
                    if st == "He+(1S)":
                        continue
                    b = res[st][0]["E7_MHz"] - res["He+(1S)"][0]["E7_MHz"]
                    m = res[st][1]["E7_MHz"] - res["He+(1S)"][1]["E7_MHz"]
                else:
                    b, m = res[st][0][label], res[st][1][label]
                printed = t5[(T5_ROWS[label], st)]["value"]
                rep, rnd, trn = compare(b, m, printed)
                rows.append((label, st, m, b, printed, rep, rnd, trn))
                w(f"  {label:<11} {st:<8} {fmt(m, 6):>16}  +/-{b.rad().str(2, radius=False):>9}  {printed:>10}  "
                  f"{fmt(m - arb(printed), 2):>10}  {'yes' if rep else 'NO':<4} {'yes' if rnd else 'no':<4} {'yes' if trn else 'no'}")
        n_rep = sum(1 for r in rows if r[5])
        n_rnd = sum(1 for r in rows if r[6])
        n_either = sum(1 for r in rows if r[5] or r[7])
        w(f"  {len(rows)} entries; reproduced (overlap) {n_rep}; round to the printed digits {n_rnd}; "
          f"reproduced or consistent with truncation {n_either}.")
        w("  Not reproduced: " + (", ".join(f"{r[0]} {r[1]}" + (" (consistent with truncation)" if r[7] else "")
                                         for r in rows if not r[5]) or "none"))
        w("")
        return rows

    rows = table(passes["printed"], "Pass 1. Every formula as printed (beta = +27.25990948 in E_L(He+); E_VP(He+) from "
                 "PYP21r line 2215 as printed, with no 1/pi):")
    rows_corr = table(passes["corrected"], "Pass 2. With the two typo corrections traced in REPORT.md (beta = -27.25990948; "
                      "PYP21r line 2215 times 1/pi); nothing else changed:")
    rows_spin2 = table(passes["spin2"], "Pass 3. As pass 2, but the spin-dependent rows of Tables 2-3 counted twice in "
                       "E_SE^sec (the reading under which Table 5's E_SE follows; see REPORT.md):")
    results = passes["corrected"]

    # Table 5's own arithmetic: the printed rows added up and converted.
    w("Table 5's own arithmetic (printed entries only):")
    unit = constants(False)["unit_MHz"]
    for st in ("2^3S", "2^3P", "He+(1S)"):
        s = sum((arb(t5[(T5_ROWS[k], st)]["value"]) for k in ("E_L", "E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch")), arb(0))
        w(f"  {st:<8} sum of the six printed rows = {fmt(s, 3)}  (printed E7 = {t5[(T5_ROWS['E7'], st)]['value']});"
          f"  printed E7 x 2 R c alpha^5 = {fmt(arb(t5[(T5_ROWS['E7'], st)]['value']) * unit, 4)} MHz"
          f"  (printed {t5[(T5_ROWS['E7_MHz'], st)]['value']})")
    for st in STATES:
        d = arb(t5[(T5_ROWS["E7_MHz"], st)]["value"]) - arb(t5[(T5_ROWS["E7_MHz"], "He+(1S)")]["value"])
        w(f"  {st:<8} printed E7[MHz](He) - E7[MHz](He+) = {fmt(d, 3)}  (printed He - He+ = {t5[(T5_ROWS['He-He+_MHz'], st)]['value']})")
    w(f"  1 alpha^7 m = 2 R c alpha^5 = {fmt(unit, 7)} MHz with the Table 6 constants")
    w("")

    # The "Prev. theory" row is not a formula output: it quotes PPY17 (Pachucki, Patkos & Yerokhin,
    # Phys. Rev. A 95, 062510 (2017), arXiv:1704.06902v4), Table 1, row alpha^7.
    w("Prev. theory row against PPY17 Table 1 (tab:energy), row alpha^7, column (m/M)^0:")
    for st in STATES:
        prev = t5[("Prev. theory \\cite{pachucki:17:heSummary}", st)]["printed"]
        ppy = [r["printed"] for r in records if r["key"] == "PPY17" and r["state"] == st
               and r["location"] == f"Table 1 (tab:energy), row '$\\alpha^7$' in the {st} block, column '(m/M)^0'"]
        w(f"  {st}: PYP21 Table 5 prints {prev}; PPY17 prints {ppy[0]}: {'same' if [prev] == ppy else 'DIFFERENT'}")
    w("")

    # Uncertainties printed in Table 5 against those of Table 1.
    w("Printed uncertainties: E_L = E_L1 + E_L2 + E_L3 with Table 1 uncertainties combined")
    for st in STATES:
        us = [Decimal(r["uncertainty"]) for r in pyp21(records, 1) if r["state"] == st]
        quad = sum(u * u for u in us).sqrt()
        w(f"  {st}: Table 1 uncertainties {', '.join(str(u) for u in us)}; in quadrature {quad:.4f}; linearly {sum(us)}; "
          f"printed for E_L and E7: {t5[(T5_ROWS['E_L'], st)]['uncertainty']}, {t5[(T5_ROWS['E7'], st)]['uncertainty']}")
    w("")

    # Alternative readings, tested to trace mismatches and ambiguities.
    w("Alternative readings (each changes one thing; reproduced = overlap with the printed value):")
    alt = [
        ("He+ E_L with beta = -27.25990948 (only change)", "He+(1S)", "E_L",
         evaluate_heplus(True, variant="beta_only"), evaluate_heplus(False, variant="beta_only")),
        ("He+ E_VP with PYP21r line 2215 times 1/pi (only change)", "He+(1S)", "E_VP",
         evaluate_heplus(True, variant="vp_only"), evaluate_heplus(False, variant="vp_only")),
    ]
    for st in STATES:
        alt.append((f"E_SE with only the Q_D rows of Table {2 if st == '2^3S' else 3} counted twice",
                    st, "E_SE", evaluate_state(inp, st, True, "D_rows_twice"), evaluate_state(inp, st, False, "D_rows_twice")))
        alt.append((f"E_exch with Table {2 if st == '2^3S' else 3} row 2 read as the 1/r^3 sum (prefactor -7/(6 pi) applied)",
                    st, "E_exch", evaluate_state(inp, st, True, "exch_reading_B"), evaluate_state(inp, st, False, "exch_reading_B")))
    for text, st, label, b_all, m_all in alt:
        printed = t5[(T5_ROWS[label], st)]["value"]
        rep, rnd, trn = compare(b_all[label], m_all[label], printed)
        w(f"  {text}: {st} {label} = {fmt(m_all[label], 6)} against printed {printed}: reproduced {'yes' if rep else 'NO'}")
    w("")

    # Sizes of pieces that decide the readings.
    w("Pieces (from the midpoints):")
    for st in STATES:
        env = results[st][1]["_env"]
        w(f"  {st}: E_exch first order {fmt(ev(fm.EXCH_FIRST, env), 6)}, E_exch^sec {fmt(ev(fm.EXCH_SEC, env), 6)}; "
          f"E_SE first order {fmt(ev(fm.SE_FIRST, env), 6)}, E_SE^sec {fmt(ev(fm.SE_SEC, env), 6)}; "
          f"E_VP first order {fmt(ev(fm.VP_FIRST, env), 6)}, E_VP^sec {fmt(ev(fm.VP_SEC, env), 6)}")
    c = constants(False)
    w(f"  three-loop bracket of eq:QED3 = {fmt(to_arb(fm.RAD3_BRACKET, c), 12)}; a_4 = Li_4(1/2) = {fmt(c['a4'], 12)}")
    hp = results["He+(1S)"][1]
    w(f"  He+: E_L + E_SE = {fmt(hp['E_L'] + hp['E_SE'], 6)} (Lambda-independent); "
      f"E_L + E_SE + E_VP = {fmt(hp['E_L'] + hp['E_SE'] + hp['E_VP'], 6)}")
    a60 = (hp["E_L"] + hp["E_SE"]) / (arb(ZVAL)**6 / arb.pi())
    lz = -2 * c["lnZa"]
    a61 = arb(28) / 3 * arb.const_log2() - arb(21) / 20
    w(f"  He+: (E_L + E_SE)/(Z^6/pi) = {fmt(a60, 9)}; minus A62 L^2 + A61 L (A62 = -1, A61 = 28/3 ln2 - 21/20, "
      f"L = ln (Z alpha)^-2) leaves A60 = {fmt(a60 + lz**2 - a61 * lz, 9)}")
    w("")
    # E_rad2 needs only Q1 and B50: which B50 values make the printed entries round correctly?
    w("B_50 values for which the printed E_rad2 entries are reproduced (enclosure overlap):")
    lo_all, hi_all = None, None
    for st in ("2^3S", "2^3P", "He+(1S)"):
        env = results[st][1]["_env"]
        q1 = env["Q1"] if st != "He+(1S)" else to_arb(fm.Q1_HEPLUS.subs(fm.Z, ZVAL), env)
        fac = arb(ZVAL)**2 / (2 * arb.pi()**2) * q1
        p = ball(t5[(T5_ROWS["E_rad2"], st)]["value"])
        q1r = results[st][0]["_env"]["Q1"] if st != "He+(1S)" else q1
        facr = arb(ZVAL)**2 / (2 * arb.pi()**2) * q1r
        b_range = p / facr
        lo = Decimal(b_range.lower().str(12, radius=False))
        hi = Decimal(b_range.upper().str(12, radius=False))
        lo_all = lo if lo_all is None else max(lo_all, lo)
        hi_all = hi if hi_all is None else min(hi_all, hi)
        w(f"  {st}: printed {t5[(T5_ROWS['E_rad2'], st)]['value']} needs B_50 in [{lo:.6f}, {hi:.6f}]")
    w(f"  all three: [{lo_all:.6f}, {hi_all:.6f}]; printed B_50 = -21.55447(13)")
    w("")
    for name, rr in (("pass 1, as printed", rows), ("pass 2, typos corrected", rows_corr),
                     ("pass 3, spin rows twice", rows_spin2)):
        n_rep = sum(1 for r in rr if r[5])
        n_rnd = sum(1 for r in rr if r[6])
        n_either = sum(1 for r in rr if r[5] or r[7])
        w(f"Summary ({name}): {len(rr)} entries; reproduced (overlap) {n_rep}; round to the printed digits {n_rnd}; "
          f"reproduced or consistent with truncation {n_either}. Not reproduced: "
          + (", ".join(f"{r[0]} {r[1]}" for r in rr if not r[5]) or "none"))
    return "\n".join(out) + "\n", {"as_printed": rows, "corrected": rows_corr, "spin2": rows_spin2}


def Z_half_ulp_virial():
    """Bound on |E0 - (-Z Q53 + Q7/2)| from rounding Q53 and Q7 to 6 decimals."""
    return f"{ZVAL * 0.5e-6 + 0.25e-6:.2e}"


if __name__ == "__main__":
    text, _ = run()
    print(text, end="")
