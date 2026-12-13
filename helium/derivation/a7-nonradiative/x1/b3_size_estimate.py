"""Task X1, step 3 side result: rough energy size of the b3 term of H_4 (claim P-012). ESTIMATE.

Exploratory (DEVIATIONS.md D-001). If the b3 term found in step 3 (middle_e4_output.txt section 4,
b3(H_4) = -32/15 + (8/5) ln 2, absent from PYP20's H_4,3) is real and not compensated elsewhere, how
large is it? In PYP20's final operator (arXiv:2004.12728v2, eq:H7exch, lines 1926-1928) the b3
structure appears as -(2Z/(15 pi)) (r1.r)/(r1^3 r^3) (bracket) + (1<->2); the b3 total maps to it as
bracket = (15/8) b3 (this fixes PYP20's printed ln(2 lambda) and -3 ln 2 entries from the b3 total
of lines 1726-1729: (15/8)(8/15) = 1 and (15/8)(-8/5) = -3). So the extra term changes the
coefficient of Z (r1.r)/(r1^3 r^3) by -b3/(4 pi) (units alpha^7 m), and the energy by

    dE = alpha^7 m c^2 * (-b3/(4 pi)) * Z * 2 <Q18>,

with Q18 = (r1.r)/(r1^3 r^3) (PYP21 Table 4, transcription-checked, claim T-002) and the factor 2 for
the (1<->2) partner, which has the same expectation value for |phi|^2 symmetric in 1 <-> 2.

How the uncertainty is obtained: the inputs are exact (b3) or published to 5 digits (Q18) and
alpha^7 m c^2 is evaluated without recoil corrections (relative error of order m/M ~ 1e-4), so the
numbers below are good to about 3 digits AS ARITHMETIC; the real uncertainty is whether the term
belongs in the energy at all (P-012 is unconfirmed). Label: estimate, not a result.

Run: python3 b3_size_estimate.py  (seconds) -> b3_size_estimate_output.txt
"""

import pathlib

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[3]

ALPHA = mp.mpf("7.2973525693e-3")       # CODATA 2018 fine-structure constant
RINF_C = mp.mpf("3.2898419602508e15")   # CODATA 2018 Rydberg frequency R_inf c, Hz


def q18_values():
    """<Q18> for 2^3S and 2^3P from helium/targets/reference_values.yaml (PYP21 Table 4)."""
    text = (ROOT / "helium" / "targets" / "reference_values.yaml").read_text().split("\n  - ")
    out = {}
    for block in text:
        if "Q_{18}" in block and 'key: "PYP21"' in block:
            state = block.split('state: "')[1].split('"')[0]
            out[state] = mp.mpf(block.split('value: "')[1].split('"')[0])
    return out


def main(path=None):
    path = path or (HERE / "b3_size_estimate_output.txt")
    mp.mp.dps = 20
    b3 = -mp.mpf(32) / 15 + mp.mpf(8) / 5 * mp.log(2)
    coef = -b3 / (4 * mp.pi)
    unit_khz = ALPHA**5 * 2 * RINF_C / 1000  # alpha^7 m c^2 / h in kHz
    lines = [
        "X1 step 3 side result: rough size of the b3 term of H_4 (claim P-012). ESTIMATE, exploratory (D-001).",
        f"b3(H_4) = -32/15 + (8/5) ln 2 = {mp.nstr(b3, 12)}",
        f"change of PYP20's bracket multiplying -(2Z/(15 pi)) (r1.r)/(r1^3 r^3): (15/8) b3 = -4 + 3 ln 2 = {mp.nstr(15 * b3 / 8, 12)}",
        f"change of the coefficient of Z (r1.r)/(r1^3 r^3), units alpha^7 m: -b3/(4 pi) = {mp.nstr(coef, 12)}",
        f"alpha^7 m c^2 / h = {mp.nstr(unit_khz, 8)} kHz (CODATA 2018 alpha and R_inf c; no recoil)",
    ]
    q18 = q18_values()
    dE = {}
    for state in ("2^3S", "2^3P"):
        dE[state] = coef * 2 * 2 * q18[state] * unit_khz  # Z = 2, factor 2 for (1<->2)
        lines.append(f"{state}: <Q18> = {q18[state]} (PYP21 Table 4) -> dE = {mp.nstr(dE[state], 3)} kHz (estimate)")
    lines.append(f"2^3S ionization energy (He+ has no such term): {mp.nstr(-dE['2^3S'], 3)} kHz; "
                 f"2^3S-2^3P transition: {mp.nstr(dE['2^3P'] - dE['2^3S'], 3)} kHz (estimates)")
    lines.append("For scale: the 2^3S ionization-energy anomaly is 477(52) kHz (claim T-001).")
    text = "\n".join(lines) + "\n"
    pathlib.Path(path).write_text(text)
    print(text, end="")
    return dE


if __name__ == "__main__":
    main()
