#!/usr/bin/env python3
"""W5: compare stage D8 part 2c (d8_vp_hydrogen.json) with the known hydrogen-like Uehling alpha (Z alpha)^6 result.

Run only after d8_vp_hydrogen.json was pushed (commit 675c4f6, before this script existed).

References, as transcribed and cross-checked by task C8 (helium/checks/c8/c8_hydrogenic.py and REPORT.md, row "He+
E_VP"; the constants are imported from that script, not retyped here):
  - V61 = -2/15 for nS: CODATA 2022 (arXiv:2409.03787v1, line 1501) and EGS01 (Eides, Grotch, Shelyuto, Phys. Rep. 342,
    63 (2001), arXiv:hep-ph/0002158v2, REVIEW.TEX line 3442);
  - the 1S and 2S constants: EGS01 lines 3461-3463 (Mohr's 1S result) and 3466-3468, and YPP19 lines 273-274;
  - n = 3 to 5: only the paper's own formula, PYP21r (arXiv:2012.00503v2) line 2215, with the 1/pi that C8 found
    missing there restored (C8's finding F2). That row is a comparison with the paper, not with an independent source.

  python helium/w5/compare_d8d.py [--sources DIR] > helium/w5/compare_d8d_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
import c8_hydrogenic as c8  # noqa: E402

FRAGMENTS = [
    ("hydrogenic Uehling formula", 2215,
     r"E^{en}_{\textrm{Ue}}({\rm hydr},nS) =Z^6\bigg[\frac{19}{35\,n^5} - \frac{4}{15\,n^4} - \frac{1724}{1575\,n^3}"),
    ("hydrogenic Uehling formula, logs", 2215,
     r"+ \frac{4}{15\,n^3}\bigg(\gamma + \Psi(n) - \ln\frac{n}{2}\bigg)-\frac{2}{15n^3}\ln\big[(Z\alpha)^{-2}\big]\bigg]"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d8_vp_hydrogen.json").read_text())
    print("W5 stage D8 part 2c: the hydrogen-like Uehling alpha (Z alpha)^6 nS term, ours against the known result")
    print("Ours: helium/w5/d8_vp_hydrogen.json (pushed in 675c4f6 before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked (PYP21r): " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("References: C8's transcriptions (helium/checks/c8/c8_hydrogenic.py), imported.")
    print("Units: coefficients of alpha (Z alpha)^6/(pi n^3) m; L = ln((Z alpha)^-2).")
    L = c8.Lsym
    refs = {
        "1s": ("EGS01 3461-3463 (Mohr)", sp.expand(c8.VP_1S_EGS01)),
        "2s": ("EGS01 3466-3468", sp.expand(c8.VP_2S_EGS01)),
    }
    # YPP19's constants as a second transcription of the same 1S and 2S values
    ypp = {"1s": c8.V60_1S_YPP19, "2s": c8.V60_2S_YPP19}
    # PYP21r line 2215 as C8 transcribed it (no 1/pi), times 1/pi restored; in units alpha (Z alpha)^6/(pi n^3) m:
    # multiply by n^3 / Z^6 (the printed formula is in alpha^7 m with Z^6 in front)
    n = c8.n
    pyp = sp.expand(c8.UE_PYP21R_PRINTED * n**3 / c8.Zs**6)
    rows = []
    for st, v in ours["states"].items():
        k = int(st[0])
        o61, o60 = sp.sympify(v["V61"]), sp.sympify(v["V60"])
        rows.append((f"{st}: V61 (CODATA22 1501, EGS01 3442)", o61, c8.V61_CODATA22))
        if st in refs:
            name, e = refs[st]
            rows.append((f"{st}: V60 ({name})", o60, sp.expand(e - e.coeff(L) * L)))
            rows.append((f"{st}: V61 from the same ({name})", o61, e.coeff(L)))
            rows.append((f"{st}: V60 (YPP19 {273 if st == '1s' else 274})", o60, ypp[st]))
        p = sp.expand(sp.expand_func(pyp.subs(n, k)))
        rows.append((f"{st}: V60 (PYP21r 2215, 1/pi restored; the paper's own formula)", o60, sp.expand(p - p.coeff(L) * L)))
        rows.append((f"{st}: V61 (PYP21r 2215, 1/pi restored)", o61, p.coeff(L)))
        rows.append((f"{st}: 1/eps pole of E_Ue^en (must vanish)", sp.sympify(v["pole"]), 0))
    print("")
    w = max(len(r[0]) for r in rows)
    print(f"  {'row (source, line)':<{w}}  {'ours':<34}  {'reference':<34}  result")
    n_eq = 0
    for name, o, p in rows:
        eq = sp.simplify(sp.expand_log(sp.sympify(o) - sp.sympify(p), force=True)) == 0
        n_eq += eq
        print(f"  {name:<{w}}  {str(o):<34}  {str(p):<34}  {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("The 1S and 2S rows test the whole one-electron chain against results by other authors (EGS01, Mohr): S_HR,")
    print("the rewriting (D3 parts 1, 2a, 2b), H_L^en and E_H^en (D8 parts 1, 2a, 2b) and the hydrogenic values (D7).")
    print("They do not test the electron-electron and two-electron terms of the helium operator.")


if __name__ == "__main__":
    main()
