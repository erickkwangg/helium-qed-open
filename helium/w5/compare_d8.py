"""W5: compare stage D8's derived vacuum-polarization coefficients with the printed ones (VP3).

Run only after d8_vp_lowenergy.json was pushed (it was, in commit 180f2cf, before this script
existed). Reads our exact coefficients from d8_vp_lowenergy.json and compares them with the
coefficients printed in PYP21r (arXiv:2012.00503v2, hela7rad_corrected2.tex) and PYP21
(arXiv:2103.01037v2, hea7lamb_v2.tex), each cited by file line. Exact coefficients: the outcome
is "equal" or "differ" (no u). Then the size of any difference in E_VP, with Q_6T from PYP21
Table 4 and from our own value (H3's, through H5's reader), in alpha^7 m and kHz.

  python helium/w5/compare_d8.py [--sources DIR]  > helium/w5/compare_d8_output.txt

With --sources, DIR holds pyp21r/hela7rad_corrected2.tex and pyp21/hea7lamb_v2.tex, and the
script checks that each cited line contains its LaTeX fragment.
"""

import argparse
import json
import math
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

# (name, printed value, paper, line, LaTeX fragment on that line, what it is)
PRINTED = [
    ("uehling m1", sp.Rational(1, 15), "pyp21r", 2066, r"\frac{\alpha}{15\pi}\,q^2", "omega(q^2) = (alpha/15pi) q^2 + ..."),
    ("uehling m2", sp.Rational(1, 140), "pyp21r", 2066, r"\frac{\alpha}{140\pi}\,q^4", "... + (alpha/140pi) q^4"),
    ("en leading kernel / Z", sp.Rational(-4, 15), "pyp21r", 2072, r"-\frac{4\,\alpha^2}{15}Z\,\delta^d(r_1)", "delta V^(1) = -(4 alpha^2/15) Z delta(r_1) + (1<->2)"),
    ("en q^2 kernel / Z", sp.Rational(13, 210), "pyp21r", 2098, r"-\frac{13\,\alpha^2}{210 }\vec\nabla^2 Z\,\delta^d(r_1)", "H_L^en = -(13 alpha^2/210) nabla^2 Z delta(r_1) + (1<->2)"),
    ("ee pdp from the q^4 moment (H_L1^ee)", sp.Rational(4, 35), "pyp21r", 2237, r"\frac{4\alpha^2}{35 }\vec p\,\delta^d(r)\,\vec p", "H_L1^ee = (alpha^2/35) nabla_1^2 delta(r) + (1<->2) = (4 alpha^2/35) p delta p"),
    ("ee pdp from the leading moment (H_L2^ee)", sp.Rational(4, 15) * sp.Rational(8, 3), "pyp21r", 2267, r"\bigg(\frac{4\alpha^2}{15}\bigg)\,\frac83\vec p\,\delta^3(r)\,\vec p", "H_L2^ee = (4 alpha^2/15)(8/3) p delta p"),
    ("ee pdp total (H_VP^ee)", sp.Rational(52, 63), "pyp21r", 2273, r"\frac{52}{63}\,\vec p\,\delta^3(r)\,\vec p", "H_VP^ee = (52/63) p delta p"),
    ("ee pdp total in VP:total", sp.Rational(52, 63), "pyp21r", 2299, r"\frac{52}{63}\vec p\,\delta^3(r)\,\vec p", "VP:total"),
    ("ee pdp total in PYP21 (13/63 Q_6T / pi, Q_6T = 4 pi <p delta p>)", sp.Rational(13, 63) * 4, "pyp21", 391, r"\frac{13}{63} Q_{6T}", "E_VP: (1/pi)(13/63) Q_6T"),
]

# lines that show the "+(1<->2)" of each electron-electron part (for the record)
DOUBLING_LINES = [
    ("pyp21r", 2236, r"=\frac{\alpha^2}{35 }\vec\nabla_1^2 \delta^d(r) + (1\leftrightarrow2)"),
    ("pyp21r", 2254, r"\nonumber \\ &&+(1\leftrightarrow2)\,."),
]

SOURCE_FILES = {"pyp21r": ("pyp21r", "hela7rad_corrected2.tex"), "pyp21": ("pyp21", "hea7lamb_v2.tex")}


def check_sources(src):
    bad = []
    cache = {}
    for name, _, paper, line, frag, _ in PRINTED:
        sub, fn = SOURCE_FILES[paper]
        if paper not in cache:
            cache[paper] = (Path(src) / sub / fn).read_text().splitlines()
        text = cache[paper][line - 1]
        if frag.replace(" ", "") not in text.replace(" ", ""):
            bad.append((name, paper, line))
    for paper, line, frag in DOUBLING_LINES:
        sub, fn = SOURCE_FILES[paper]
        if paper not in cache:
            cache[paper] = (Path(src) / sub / fn).read_text().splitlines()
        if frag.replace(" ", "") not in cache[paper][line - 1].replace(" ", ""):
            bad.append(("doubling", paper, line))
    return bad


def q6t_values():
    """Q_6T for 2^3S and 2^3P: Table 4 (reference_values.yaml) and ours (H3, read by H5's reader)."""
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
    import c0_reassemble  # noqa: E402  (its minimal reader; PyYAML is not pinned)
    recs = c0_reassemble.load_records()
    table4 = {}
    for r in recs:
        loc = r.get("location", "")
        if "Table 4 (oprsQ1)" in loc and "Q_{6T}" in loc:
            table4[r["state"]] = float(r["value"])
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
    import assemble_h5  # noqa: E402
    ours = {}
    for st in ("2^3S", "2^3P"):
        v, u, _ = assemble_h5.our_values(st)["Q6T"]
        ours[st] = (v, u)
    return table4, ours


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()

    ours = json.loads((HERE / "d8_vp_lowenergy.json").read_text())
    Z = sp.Symbol("Z", positive=True)
    parts = {k: sp.Rational(v) for k, v in ours["ee_pdp_coefficient_parts"].items()}
    ours_map = {
        "uehling m1": sp.Rational(ours["uehling_moments"][0]),
        "uehling m2": sp.Rational(ours["uehling_moments"][1]),
        "en leading kernel / Z": sp.sympify(ours["en_leading_kernel_alpha2"], locals={"Z": Z}) / Z,
        "en q^2 kernel / Z": sp.sympify(ours["en_q2_kernel_coefficient_alpha2"], locals={"Z": Z}) / Z,
        "ee pdp from the q^4 moment (H_L1^ee)": [v for k, v in parts.items() if k.startswith("m2")][0],
        "ee pdp from the leading moment (H_L2^ee)": [v for k, v in parts.items() if k.startswith("m1")][0],
        "ee pdp total (H_VP^ee)": sp.Rational(ours["ee_pdp_coefficient_alpha2_total"]),
        "ee pdp total in VP:total": sp.Rational(ours["ee_pdp_coefficient_alpha2_total"]),
        "ee pdp total in PYP21 (13/63 Q_6T / pi, Q_6T = 4 pi <p delta p>)": sp.Rational(ours["ee_pdp_coefficient_alpha2_total"]),
    }

    print("W5 stage D8: our derived vacuum-polarization coefficients against the printed ones (VP3)")
    print("Ours: helium/w5/d8_vp_lowenergy.json (pushed in 180f2cf before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"Source lines checked against the LaTeX files: {'all fragments found' if not bad else bad}")
    else:
        print("Source lines not re-checked (run with --sources DIR to check them).")
    print("")
    print(f"{'quantity':<62} {'ours':>10} {'printed':>10} {'ours/printed':>13}  outcome   source")
    for name, val, paper, line, frag, what in PRINTED:
        o = ours_map[name]
        ratio = sp.nsimplify(o / val)
        outcome = "equal" if sp.simplify(o - val) == 0 else "differ"
        print(f"{name:<62} {str(o):>10} {str(val):>10} {str(ratio):>13}  {outcome:<8}  {paper} line {line}")
    print("")
    print("Reading: the Uehling moments, the electron-nucleus operators (leading and low-energy) and the")
    print("leading electron-electron term (4/15) delta^3(r), counted once, are as printed. Both")
    print("electron-electron alpha^7 parts are exactly half the printed ones, so the total is 26/63, not 52/63.")
    print("The printed parts each carry a '+(1<->2)' (PYP21r lines 2236 and 2254) on an amplitude that,")
    print("in our derivation, already holds both electrons' vertex expansions: one photon, one insertion.")
    print("")

    # Size in E_VP
    c_ours = sp.Rational(ours["ee_pdp_coefficient_alpha2_total"])
    c_pr = sp.Rational(52, 63)
    dc = float(c_ours - c_pr)
    alpha = 1 / 137.035999206
    Ryd = 3.2898419602508e15  # Hz, PYP21 Table 6 caption
    unit_khz = 2 * Ryd * alpha ** 5 / 1e3  # 1 alpha^7 m in kHz
    table4, ours_q = q6t_values()
    print("Size of the difference in E_VP: Delta E_VP = (26/63 - 52/63) <p delta^3(r) p> = -(26/63) Q_6T/(4 pi)")
    print(f"(1 alpha^7 m = {unit_khz:.4f} kHz with PYP21 Table 6's R_inf c and alpha)")
    deltas = {}
    for st in ("2^3S", "2^3P"):
        q_t4 = table4[st]
        q_o, u_o = ours_q[st]
        d_t4 = dc * q_t4 / (4 * math.pi)
        d_o = dc * q_o / (4 * math.pi)
        deltas[st] = d_o
        print(f"  {st}: Q_6T = {q_t4} (Table 4), {q_o:.9f} (ours, u {u_o:.1e}); "
              f"Delta E_VP = {d_t4:+.6f} alpha^7 m (Table 4's Q_6T), {d_o:+.6f} (ours) = {d_o * unit_khz:+.4f} kHz")
    print("  He+(1S): no electron-electron term, Delta = 0.")
    dtr = deltas["2^3P"] - deltas["2^3S"]
    print(f"  2^3S-2^3P transition (E(2^3P) - E(2^3S)): {dtr:+.6f} alpha^7 m = {dtr * unit_khz:+.4f} kHz")
    print(f"  2^3S ionization energy (E_I = E(He+) - E(2^3S) moves by -Delta): {-deltas['2^3S'] * unit_khz:+.4f} kHz,"
          f" against the 477(52) kHz anomaly: {abs(deltas['2^3S']) * unit_khz / 477 * 100:.3f} % of it")
    print("")
    print("Status: our coefficient is exact and derived; not yet checked by the blind checker W5c or an expert.")
    print("Under POLICIES.md this is a suspected error in a published formula, to be confirmed before any")
    print("use outside this repository. It changes Table 5's E_VP by less than one unit of its last printed")
    print("digit for 2^3S (0.001) and by about 2.5 units for 2^3P.")


if __name__ == "__main__":
    main()
