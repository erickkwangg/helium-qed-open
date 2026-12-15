#!/usr/bin/env python3
"""Task R3 (W2): assemble the m alpha^5 contribution to the 2^3S ionization energy (infinite mass).

    python helium/w2/assemble_e5.py        # writes e5_formula_check_output.txt (and e5_23S.json)

With first_order_23S.json (E5 = c_const - c_log ln k0 for helium and for He+(1s)) and this
project's hydrogen-like ln k0(1s) (hydrogen_1s.json; He+ has ln k0(1s) + ln 4):

    E5_ion = [c_const - c_log ln k0(He)] - [c_const_ion - c_log_ion (ln k0(1s) + ln 4)],
    in MHz: times 2 R_inf c alpha^3 (w2_formulas.mhz_per_unit(5)).

Two outputs:
1. A formula check, labelled as such: the same assembly with the *published* helium ln k0
   (K19 = Korobov, arXiv:1905.08248v2, Table 1) in place of ours. It tests the formula, the
   first-order pieces and the He+ subtraction, not our Bethe logarithm. It is not the gate
   comparison.
2. e5_23S.json, only once bethe_log_23S.json (our own helium ln k0 with its u) exists.
Uncertainties are added linearly (PREREGISTRATION.md section 2). Estimates.
"""
import json
import pathlib
import sys
from decimal import Decimal, getcontext

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_w2 as cw  # noqa: E402
import w2_formulas as fm  # noqa: E402

getcontext().prec = 40


def assemble(lnk0, u_lnk0, hydrogen=None):
    """hydrogen: (ln k0(1s), u) as strings; default run 1's hydrogen_1s.json. The own-value row
    passes the hydrogen value that its helium ln k0 was built on (bethe_log_23S.json)."""
    fo = json.loads((HERE / "first_order_23S.json").read_text())
    h = json.loads((HERE / "hydrogen_1s.json").read_text())
    v = {k: Decimal(x) for k, x in fo["values"].items()}
    u = {k: Decimal(x) for k, x in fo["u"].items()}
    h_value, h_u = hydrogen if hydrogen is not None else (h["values"]["lnk0_1s"], h["u"]["lnk0_1s"])
    lnk0_ion = Decimal(h_value) + Decimal(str(sp.N(sp.log(4), 35)))
    u_ion = Decimal(h_u)
    mhz = Decimal(str(sp.N(fm.mhz_per_unit(5), 35)))
    e5 = (v["E5_const"] - v["E5_log_coefficient"] * lnk0) - (v["E5_const_ion"] - v["E5_log_coefficient_ion"] * lnk0_ion)
    u_e5 = (u["E5_const"] + u["E5_log_coefficient"] * lnk0 + v["E5_log_coefficient"] * u_lnk0
            + v["E5_log_coefficient_ion"] * u_ion)
    return e5, u_e5, mhz, v["E5_log_coefficient"]


def main():
    records = cw.load_targets()
    k19 = cw.find(records, "K19", "row '2', column 'n^3S'", state="n^3S")
    ref = cw.find(records, "PYP21", "row '$\\alpha^5$' in the 2^3S block, column '(m/M)^0'")
    e5, u_e5, mhz, slope = assemble(Decimal(k19["value"]), Decimal(k19["uncertainty"]))
    lines = ["R3 (W2): formula check of the m alpha^5 assembly for helium 2^3S (NOT the gate comparison)",
             "Our first-order pieces and our hydrogen-like ln k0(1s), with the PUBLISHED helium ln k0",
             f"(K19 Table 1: {k19['printed']}) in place of our own. Estimates.",
             f"  E5 (ionization, infinite mass) = {e5:.12f} alpha^5 m,  u = {u_e5:.1e}",
             f"                                 = {e5 * mhz:.6f} MHz,  u = {u_e5 * mhz:.1e} MHz",
             f"  PYP21 Table 6, alpha^5, (m/M)^0: {ref['printed']} MHz;  difference {e5 * mhz - Decimal(ref['value']):+.6f} MHz",
             f"  Sensitivity: d E5 / d ln k0 = {-slope * mhz:.1f} MHz per unit of ln k0, so 0.001 MHz needs",
             f"  our helium ln k0 to {Decimal('0.001') / (slope * mhz):.1e}."]
    text = "\n".join(lines) + "\n"
    (HERE / "e5_formula_check_output.txt").write_text(text)
    sys.stdout.write(text)
    own = HERE / "bethe_log_23S.json"
    if own.exists():
        b = json.loads(own.read_text())
        hydrogen = (b["hydrogen_lnk0_1s"], b["u_hydrogen"]) if "hydrogen_lnk0_1s" in b else None
        e5, u_e5, mhz, _ = assemble(Decimal(b["values"]["lnk0"]), Decimal(b["u"]["lnk0"]), hydrogen=hydrogen)
        out = {"label": "estimate; our own helium ln k0 (bethe_log_23S.json) and first-order pieces",
               "values": {"E5": str(e5), "E5_MHz": str(e5 * mhz)},
               "u": {"E5": str(u_e5), "E5_MHz": str(u_e5 * mhz)}}
        (HERE / "e5_23S.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
