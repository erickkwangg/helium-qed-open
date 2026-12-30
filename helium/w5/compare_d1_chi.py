#!/usr/bin/env python3
"""W5: stage D1 part 2's chi (d1_chi_sym.json, pushed in e747bde; from d1_chi_hard.json, 3aafa91) against our own
earlier values and the printed one. Written after both were pushed.

Ours: chi = chi_-1/eps + chi_0 + O(eps), from its own amplitude (hard region, Feynman gauge), exact in eps.
Targets:
  - 26b's chi_-1 = -1/3 (our own: the pole cancellation in E_SE needs it three times over; d7_sum, NOTES 26b);
  - 26i's chi_0 = 1/6 (our own: the matching to F_H, d7_matching.json "chi0");
  - JCP05 = arXiv:physics/0603123v1, nrqed4.tex, eq. (eta1), lines 3049-3051:
      chi^(1) = (alpha/pi)(1/6 - 1/(3 eps)), with T^(i) = q1.q2 chi^(i) (line 3039);
  - PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, line 339: chi = (alpha/pi)(1/6 - 1/(3 eps)), with the
    factor (4 pi)^eps Gamma(1 + eps) per loop pulled out (lines 341-342), our convention.
Both printed values are transcribed once, by me, here: a single reading, checked only after the blind checker W5c
re-transcribes it. The source-line check confirms the quoted LaTeX is on the cited lines, and the SHA-256 of each
file equals task C8's record (helium/checks/c8/c8_hydrogenic.py). Under PREREGISTRATION.md section 2 an exact
computation agrees only by equality.

  python helium/w5/compare_d1_chi.py [--sources DIR]   # DIR holds jcp05/nrqed4.tex and pyp21r/hela7rad_corrected2.tex
writes compare_d1_chi.json and compare_d1_chi_output.txt (the source rows only when --sources is given).
"""

import argparse
import hashlib
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
eps = sp.Symbol("epsilon")
R = sp.Rational
FILES = {"JCP05": "jcp05/nrqed4.tex", "PYP21r": "pyp21r/hela7rad_corrected2.tex"}
FRAGMENTS = [
    ("JCP05", 3039, r"T^{(i)} = q_1 \cdot q_2\,\chi^{(i)}\,,"),
    ("JCP05", 3049, r"\label{eta1}"),
    ("JCP05", 3050, r"\chi^{(1)} &=& \left(\frac{\alpha}{\pi}\right)\,"),
    ("JCP05", 3051, r"\left( \frac{1}{6} - \frac{1}{3\,\varepsilon}\right)\,,\\"),
    ("PYP21r", 331, r"\label{deltaH}"),
    ("PYP21r", 339, r"\chi = \frac{\alpha}{\pi}\bigg(\frac16-\frac{1}{3\epsilon}\bigg)\,,"),
    ("PYP21r", 342, r"\Gamma(1+\epsilon)\big]$} for each loop integration is pulled out from all matrix elements."),
]
# the printed one-loop chi in units alpha/pi, as transcribed above (one reading)
PRINTED = {"JCP05 eq. (eta1), lines 3050-3051": (R(-1, 3), R(1, 6)),
           "PYP21r line 339": (R(-1, 3), R(1, 6))}


def c8_hashes():
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
    import c8_hydrogenic as c8  # noqa: E402
    return {k: c8.SOURCES[k][2] for k in FILES}


def check_sources(src):
    texts = {k: (pathlib.Path(src) / v).read_text(errors="replace").splitlines() for k, v in FILES.items()}
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(key, line) for key, line, frag in FRAGMENTS if squash(frag) not in squash(texts[key][line - 1])]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args(argv)
    sym = json.loads((HERE / "d1_chi_sym.json").read_text())
    hard = json.loads((HERE / "d1_chi_hard.json").read_text())
    match = json.loads((HERE / "d7_matching.json").read_text())
    chi = sp.sympify(sym["chi_exact_in_eps"], locals={"epsilon": eps})
    lau = sp.series(chi, eps, 0, 1).removeO()
    chi_m1, chi_0 = sp.cancel(lau.coeff(eps, -1)), sp.cancel(lau.coeff(eps, 0))
    rows = []

    def row(name, ours, target, source):
        rows.append({"row": name, "ours": str(ours), "target": str(target), "source": source,
                     "equal": bool(sp.simplify(sp.sympify(ours) - sp.sympify(target)) == 0)})

    row("chi pole (eps^-1)", chi_m1, R(-1, 3), "ours, 26b: the pole cancellation in E_SE")
    row("chi constant (eps^0)", chi_0, sp.sympify(match["chi0"]), "ours, 26i: d7_matching.json chi0 (matching to F_H)")
    for src, (pm1, p0) in PRINTED.items():
        row("chi pole (eps^-1)", chi_m1, pm1, src)
        row("chi constant (eps^0)", chi_0, p0, src)
    # the structure T = q1.q2 chi (JCP05 line 3039): holds for the symmetrized kernel, not for one ordering's
    structure = {"symmetrized_kernel_is_chi_q1.q2": bool(sym["checks"]["3_symmetrized_kernel_is_chi_q1.q2"]),
                 "one_ordering_kernel_is_chi_q1.q2": bool(hard["checks"]["5_lam2_is_chi_times_q1.q2"])}
    src_rows = None
    if args.sources:
        missing = check_sources(args.sources)
        ref = c8_hashes()
        shas = {k: hashlib.sha256((pathlib.Path(args.sources) / v).read_bytes()).hexdigest() for k, v in FILES.items()}
        src_rows = {"fragments_found": len(FRAGMENTS) - len(missing), "fragments": len(FRAGMENTS),
                    "missing": missing, "sha256_equals_C8": {k: shas[k] == ref[k] for k in FILES}}
    out = {"stage": "W5 compare D1 part 2: chi from its own amplitude against 26b, 26i, JCP05 and PYP21r",
           "units": "alpha/pi; (4 pi)^eps Gamma(1 + eps) per loop pulled out",
           "ours": {"chi_exact_in_eps": sym["chi_exact_in_eps"], "eps^-1": str(chi_m1), "eps^0": str(chi_0)},
           "rows": rows, "structure": structure, "sources": src_rows,
           "all_rows_equal": all(r["equal"] for r in rows)}
    (HERE / "compare_d1_chi.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    lines = ["W5: stage D1 part 2's chi against 26b, 26i, JCP05 eq. (eta1) and PYP21r line 339", "Units: " + out["units"],
             f"Ours (d1_chi_sym.json): chi = {sym['chi_exact_in_eps']} = ({chi_m1})/eps + ({chi_0}) + O(eps)", "",
             "| row | ours | target | source | equal |", "|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['row']} | {r['ours']} | {r['target']} | {r['source']} | {r['equal']} |")
    lines.append("")
    lines.append(f"Structure (JCP05 line 3039, T = q1.q2 chi): {structure}")
    if src_rows:
        lines.append(f"[sources] {src_rows['fragments_found']} of {src_rows['fragments']} cited fragments found on "
                     f"their lines" + (f"; MISSING {src_rows['missing']}" if src_rows["missing"] else "")
                     + f"; SHA-256 equals C8's: {src_rows['sha256_equals_C8']}")
    lines.append(f"All {len(rows)} rows equal: {out['all_rows_equal']}")
    (HERE / "compare_d1_chi_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
