"""Compare the run 5 cold review (helper agent) with the lead's committed outputs. Run from anywhere.

The reviewer's values are copied from its report (2026-12-14, run 5): exact X_A, X_B, X_C per J, and
dS/dlambda with its third-order piece <chi_A|V - E1|chi_X> (140-digit estimates, two numerical routes).
The lead's values are read from fs_log_terms_output.txt and fs_log_d1_output.txt.
"""

import pathlib
import re

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
LEAD = HERE.parent

REVIEW_EXACT = {  # J: (X_A, X_B, X_C), report table
    0: ("1/(32*pi)", "-37/(972*pi)", "1/(81*pi)"),
    1: ("1/(64*pi)", "25/(972*pi)", "1/(162*pi)"),
    2: ("-1/(64*pi)", "1/(4860*pi)", "-1/(162*pi)"),
}
REVIEW_DSDL = sp.Float("0.0042615829773116660253222115951759440291", 40)
REVIEW_THIRD = sp.Float("0.0017993182556526760656", 22)  # <chi_A|V - E1|chi_X>, our T4a
LS = {0: -2, 1: -1, 2: 1}


def lead_exact():
    out = {}
    for line in (LEAD / "fs_log_terms_output.txt").read_text().splitlines():
        m = re.match(r"\s+J = (\d) .*A0 = (\S+);.*B0 = (\S+); C0 = (\S+)$", line)
        if m:
            out[int(m.group(1))] = tuple(sp.sympify(g) for g in m.group(2, 3, 4))
    return out


def lead_d1():
    text = (LEAD / "fs_log_d1_output.txt").read_text()
    t4a = sp.Float(re.search(r"T4a = (\S+) \(closed form\)", text).group(1), 18)
    kappa = sp.Float(re.findall(r"kappa_1 = (\S+)\n", text)[-1], 15)  # largest basis
    u = float(re.search(r"kappa_1 \(one-body.*?u = (\S+);", text).group(1))
    return t4a, kappa, u


def main():
    print("Run 5 cold review against the lead's committed values (differences computed here).")
    ours = lead_exact()
    for J in (0, 1, 2):
        rev = tuple(sp.sympify(v) for v in REVIEW_EXACT[J])
        same = [sp.simplify(a - b) == 0 for a, b in zip(rev, ours[J])]
        print(f"  J = {J}: A, B, C identical (exact): {same}")
    t4a, kappa, u = lead_d1()
    d = float(kappa - REVIEW_DSDL)
    print(f"  kappa_1: lead {kappa} (u {u:.1e}), review {sp.N(REVIEW_DSDL, 16)}; lead - review = {d:.2e} "
          f"= {d / u:.2f} u")
    print(f"  third-order piece: lead T4a {t4a}, review {sp.N(REVIEW_THIRD, 18)}; "
          f"difference {float(t4a - REVIEW_THIRD):.1e}")
    rest_lead = float(kappa - t4a)
    rest_rev = float(REVIEW_DSDL - REVIEW_THIRD)
    print(f"  pair-function part: lead T1+T2+T4b+T4c {rest_lead:.13f}, review {rest_rev:.13f}; "
          f"difference {rest_lead - rest_rev:.2e}")
    print("  effect on c1(J) if the review's kappa_1 were used, (8/3) <L.S>_J (review - lead):")
    for J in (0, 1, 2):
        print(f"    J = {J}: {float(sp.Rational(8, 3) * LS[J] * (REVIEW_DSDL - kappa)):+.1e}")


if __name__ == "__main__":
    main()
