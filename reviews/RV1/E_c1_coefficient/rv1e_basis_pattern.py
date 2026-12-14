"""RV1 area E (reviewer's own code): which of the project's basis sizes is closest to the converged value?

The project's rule (pair_function_output.txt header): estimate = value at the LARGEST basis; u = largest difference
between the largest basis and the two next-largest. For 2^3S the five bases are (12,0), (16,0), (20,0), (20,10),
(24,12); the last two add an 'extra block with the other exponent pairing'.
This script reads the project's committed by-basis sequences (read-only) and compares each entry with the
reviewer's converged value (rv1e_first_order_pair_output.txt, N = 80; ESTIMATES; for E4_1 also YP10's analytic
value 0.07693523, arXiv:1001.0406v2 Table tab:E4).
Usage: python -I rv1e_basis_pattern.py <repository root>
"""
import pathlib
import re
import sys

d = pathlib.Path(sys.argv[1]) / "helium" / "derivation" / "c1-coefficient"
REV = {"Q1 = 4 pi delta(r1)": -0.4229672607, "Q11 = 1/r1^2": -0.1909074987, "Q3 = 4 pi delta(r1)/r2": -0.3317900564,
       "Q12 = 1/(r1 r2)": -0.1232547054, "Q15 = 1/(r1^2 r2)": -0.1756238289, "Q21 = p2^2/r1^2": -0.1492934979,
       "Q22 = p1 (1/r1^2) p1": -0.275238404, "Q4 = 4 pi delta(r1) p2^2": -0.2123466902}
BASES = ["(12,0)", "(16,0)", "(20,0)", "(20,10)", "(24,12)"]


def report(name, seq, ref, u=None):
    err = [v - ref for v in seq]
    best = min(range(len(seq)), key=lambda i: abs(err[i]))
    print(f"  {name:26s} errors by basis: " + "  ".join(f"{e:+.1e}" for e in err)
          + f"   closest: {BASES[best]:8s} largest-basis error {err[-1]:+.1e}" + (f" = {abs(err[-1]) / u:.1f} u" if u else ""))


print("Project's first-order values by basis minus the reviewer's converged value, 2^3S; bases " + ", ".join(BASES))
txt = (d / "pair_function_output.txt").read_text().split("== 3S ")[1].split("\n== ")[0]
for part in re.split(r"\n  (?=\S)", txt)[1:]:
    name = part.splitlines()[0].strip()
    if name in REV:
        seq = [float(x) for x in re.search(r"A_1 by basis: (.*)", part).group(1).split(",")]
        u = float(re.search(r"\(u = ([\d.e+-]+)\)", part).group(1))
        report(name, seq, REV[name], u)
q = (d / "qt57_first_order_output.txt").read_text().split("== 3S ")[1].split("\n== ")[0]
report("Qt57 (regularized 1/r1^4)", [float(x) for x in re.search(r"Qt57_1 by basis: (.*)", q).group(1).split(",")],
       0.332505678, float(re.search(r"\(u = ([\d.e+-]+)\)", q).group(1)))
b = (d / "breit_first_order_output.txt").read_text()
for route in ("A", "B"):
    m = re.search(rf"E4_1 route {route} by basis: (.*)", b)          # first match is the 3S block
    report(f"E4_1 route {route} (vs 0.076935231)", [float(x) for x in m.group(1).split(",")], 0.076935231, 1.5e-7)
print("Reading: for the nucleus-weighted quantities (Q1, Q22, Qt57, E4_1) the (20,0) basis is the closest and the two")
print("bases with the extra block are worse, so 'largest basis' is not the best estimate and its error is about 1 u.")
