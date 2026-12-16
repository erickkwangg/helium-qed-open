#!/usr/bin/env python3
"""Task R3 (W2), run 13: E_vii, the contact part of the m alpha^6 recoil correction of helium 2^3S.

    python helium/w2/recoil_e6_vii.py        # writes e6_recoil_vii_23S.json and .txt

PYP16 (arXiv:1610.04060v1) splits the alpha^6 m^2/M correction into E_i ... E_vii (its Table 3).
E_vii = <delta_M H_8 + delta_M H_9> + delta_M <H_10 + H_11> holds delta functions at the nuclei
only (w2_formulas.e6_recoil_contact), so it needs two numbers this project already has:
D = <delta^3(r1) + delta^3(r2)> = Q1/(2 pi) and its first-order change dD = Q1'/(2 pi) under
H + x P^2/2 (recoil_e5.py, run 12). Table 3 lists contributions to the ionization energy, so the
row is helium minus He+(1s), as everywhere in this task. Estimates; preregistered work; not blind.

This is ONE of seven parts. E_i to E_vi (third-order sums and fifty operators; their published
sum is 0.17572) are not computed, so the m alpha^6 recoil row itself has no value.

Two forms are evaluated:
- "as printed": the operators as PYP16 prints them, eqs. (55) to (58). This is the Pass 1 row; it
  is the one compared with Table 3.
- "with pi": H_8 and H_9 multiplied by pi, which is what the hydrogen results give that the paper
  cites for them (w2_formulas.e6_recoil_contact_hydrogen_check). NOT compared with anything. It is
  stored so that the size of the open question is on record (NOTES.md 19).
A third block re-assembles both forms from the paper's OWN printed <Q1> and delta_M <Q1> (its
Table 1, label `oprsQ`, lines 1916: 16.592071, -49.748907 for 2^3S; 15.819309, -48.358598 for
2^3P; my transcription, not checked blind): a check that uses no number of ours.

A fourth block does the same for the three singlet states of the companion paper, PYP17s = Patkos,
Yerokhin, Pachucki, Phys. Rev. A 95, 012508 (2017), arXiv:1612.06142v2 (hesinglet.tex; e-print
SHA-256 b3b7eb7e...a4aa39fe), which prints the same H_8 and H_9 (its eqs. (29), (30), lines 305 to
310) and, for singlets, H_10 and H_11 with an extra delta^3(r12) term each (eqs. (31), (32), lines
311 to 320). Inputs: its Tables `oprsQ` (lines 1163, 1164: <Q1>, <Q2>, Q2 = 4 pi delta^3(r12)),
`oprsdQ` (lines 1261, 1262: delta_M <Q1>, delta_M <Q2>) and `Es` (line 1313: E_vii); my
transcription, not checked blind. No number of ours enters, and nothing here is a row of the table.

u of our value: |h8 + h9| u(D) + |h10 + h11| u(dD), with u(Q1) and u(Q1') as stored by recoil_e5.py.
"""

import json
import pathlib
import sys

import mpmath
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w2_formulas as fm  # noqa: E402

mpmath.mp.dps = 40
PAPER_Q1 = {"2^3S": ("16.592071", "-49.748907"), "2^3P": ("15.819309", "-48.358598")}   # <Q1>, delta_M <Q1>
PAPER_TABLE3 = {"2^3S": "-11.86715", "2^3P": "-1.89119"}       # for the text file only; the comparison is compare_w2.py's


# PYP17s: state -> (<Q1>, <Q2>, delta_M <Q1>, delta_M <Q2>, printed E_vii)
SINGLET_PAPER = {"1^1S": ("22.750526", "1.336375", "-69.398419", "-4.164065", "-152.16117"),
                 "2^1S": ("16.455169", "0.108679", "-49.370647", "-0.303860", "-9.85735"),
                 "2^1P": ("16.014493", "0.009238", "-47.548301", "-0.071149", "2.63040")}


def singlet_contact_terms():
    """Coefficients of delta^3(r12) in H_10 and H_11 of PYP17s, eqs. (31) and (32), as printed."""
    h10 = sp.pi * (6 * sp.zeta(3) / sp.pi**2 - sp.Rational(697, 27) / sp.pi**2 - 8 * sp.log(2) + sp.Rational(1099, 72))
    h11 = sp.pi * (15 * sp.zeta(3) / (2 * sp.pi**2) + sp.Rational(631, 54) / sp.pi**2 - 5 * sp.log(2) + sp.Rational(29, 27))
    return h10, h11


def evaluate_singlet(q1, q2, dq1, dq2, hydrogen_pi):
    """E_vii of a singlet state, helium minus He+(1s): the nuclear part as for triplets, plus
    (h10' + h11') times the first-order change of <delta^3(r12)> = delta_M <Q2>/(4 pi)."""
    nuclear = evaluate(q1, dq1, hydrogen_pi)[0]
    h10, h11 = (mpmath.mpf(sp.N(c, 40)) for c in singlet_contact_terms())
    return nuclear + (h10 + h11) * mpmath.mpf(dq2) / (4 * mpmath.pi)


def _num(expr):
    return mpmath.mpf(sp.N(expr.subs(fm.Z, 2), 40))


def evaluate(q1, dq1, hydrogen_pi):
    """E_vii, helium minus He+(1s), from Q1 = <4 pi delta^3(r1)> (so D = Q1/(2 pi)) and Q1'."""
    h8, h9, h10, h11 = (_num(c) for c in fm.e6_recoil_contact_coefficients(hydrogen_pi))
    d, dd = mpmath.mpf(q1) / (2 * mpmath.pi), mpmath.mpf(dq1) / (2 * mpmath.pi)
    helium = (h8 + h9) * d + (h10 + h11) * dd
    ion = _num(fm.e6_recoil_contact_hydrogenic_1s(hydrogen_pi))
    parts = {"recoil_operators": (h8 + h9) * (d - 8 / mpmath.pi), "radiative_operators": (h10 + h11) * (dd + 24 / mpmath.pi)}
    return helium - ion, helium, ion, parts, (abs(h8 + h9), abs(h10 + h11))


def main():
    recoil = json.loads((HERE / "recoil_e5_23S.json").read_text())
    q1, dq1 = recoil["values"]["Q1"], recoil["values"]["dQ1"]
    u_q1, u_dq1 = mpmath.mpf(recoil["u"]["Q1"]), mpmath.mpf(recoil["u"]["dQ1"])
    khz = mpmath.mpf(sp.N(fm.mhz_per_unit(6) * 1000 / fm.MASS_RATIO, 30))
    printed, helium, ion, parts, (c_d, c_dd) = evaluate(q1, dq1, False)
    with_pi = evaluate(q1, dq1, True)[0]
    u = (c_d * u_q1 + c_dd * u_dq1) / (2 * mpmath.pi)
    ratios = fm.e6_recoil_contact_hydrogen_check()
    result = {"state": "2^3S", "label": "estimates; E_vii of PYP16 only, one of seven parts of the m alpha^6 recoil "
                                        "correction; helium minus He+(1s); units m alpha^6 (m/M); not blind",
              "values": {"E_vii": mpmath.nstr(printed, 12)}, "u": {"E_vii": mpmath.nstr(u, 3)},
              "as_printed": {"helium": mpmath.nstr(helium, 14), "ion": mpmath.nstr(ion, 14),
                             "recoil_operators_H8_H9": mpmath.nstr(parts["recoil_operators"], 12),
                             "radiative_operators_H10_H11": mpmath.nstr(parts["radiative_operators"], 12),
                             "kHz": mpmath.nstr(printed * khz, 8)},
              "with_pi_in_H8_H9_NOT_COMPARED": {"E_vii": mpmath.nstr(with_pi, 12), "kHz": mpmath.nstr(with_pi * khz, 8),
                                                "minus_as_printed": mpmath.nstr(with_pi - printed, 10),
                                                "minus_as_printed_kHz": mpmath.nstr((with_pi - printed) * khz, 6)},
              "hydrogen_1s_ratio_printed_to_literature": {"H8_pure_recoil": str(ratios[0]), "H9_vacuum_polarization_part": str(ratios[1])},
              "kHz_per_unit": mpmath.nstr(khz, 12),
              "from_the_papers_own_table_1": {}}
    lines = ["R3 (W2), run 13: E_vii of PYP16 (contact part of the m alpha^6 recoil correction), helium minus He+(1s)",
             "units m alpha^6 (m/M); estimates; not blind; E_i to E_vi are NOT computed", "",
             f"ours, operators as printed : {result['values']['E_vii']}  (u {result['u']['E_vii']})   = {result['as_printed']['kHz']} kHz",
             f"   of which H_8 + H_9 (recoil operators)      : {result['as_printed']['recoil_operators_H8_H9']}",
             f"            H_10 + H_11 (radiative operators) : {result['as_printed']['radiative_operators_H10_H11']}",
             f"ours, H_8 and H_9 times pi : {result['with_pi_in_H8_H9_NOT_COMPARED']['E_vii']}   = "
             f"{result['with_pi_in_H8_H9_NOT_COMPARED']['kHz']} kHz   (NOT compared; difference "
             f"{result['with_pi_in_H8_H9_NOT_COMPARED']['minus_as_printed_kHz']} kHz)",
             f"hydrogen 1s, printed operator / hydrogen result: H_8: {ratios[0]}; vacuum-polarization part of H_9: {ratios[1]}",
             "", "From the paper's own printed <Q1> and delta_M <Q1> (no number of ours):"]
    for state, (pq1, pdq1) in PAPER_Q1.items():
        a = evaluate(pq1, pdq1, False)[0]
        b = evaluate(pq1, pdq1, True)[0]
        result["from_the_papers_own_table_1"][state] = {"as_printed": mpmath.nstr(a, 9), "with_pi": mpmath.nstr(b, 9),
                                                        "table_3_prints": PAPER_TABLE3[state],
                                                        "with_pi_minus_as_printed_kHz": mpmath.nstr((b - a) * khz, 5)}
        lines.append(f"  {state}: as printed {mpmath.nstr(a, 9)}; with pi {mpmath.nstr(b, 9)}; Table 3 prints {PAPER_TABLE3[state]}")
    result["from_the_singlet_papers_own_tables"] = {}
    lines += ["", "The same from the companion paper on singlet states (arXiv:1612.06142v2; its own printed inputs):"]
    for state, (pq1, pq2, pdq1, pdq2, table) in SINGLET_PAPER.items():
        a = evaluate_singlet(pq1, pq2, pdq1, pdq2, False)
        b = evaluate_singlet(pq1, pq2, pdq1, pdq2, True)
        result["from_the_singlet_papers_own_tables"][state] = {
            "as_printed": mpmath.nstr(a, 9), "with_pi": mpmath.nstr(b, 9), "table_prints": table,
            "with_pi_minus_as_printed_kHz": mpmath.nstr((b - a) * khz, 5)}
        lines.append(f"  {state}: as printed {mpmath.nstr(a, 9)}; with pi {mpmath.nstr(b, 9)}; its table prints {table}; "
                     f"difference {mpmath.nstr((b - a) * khz, 5)} kHz")
    (HERE / "e6_recoil_vii_23S.json").write_text(json.dumps(result, indent=1) + "\n")
    (HERE / "e6_recoil_vii_23S.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
