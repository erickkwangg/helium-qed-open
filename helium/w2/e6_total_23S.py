#!/usr/bin/env python3
"""Task R3 (W2), run 7: our m alpha^6 subtotal and total for helium 2^3S (infinite nuclear mass),
formed from the committed rows. Everything is an **estimate**.

    python helium/w2/e6_total_23S.py            # writes helium/w2/e6_total_23S.json

Layout of P06 (arXiv:physics/0610122v3) Table II, contributions to the ionization energy:

    Subtotal = E_Q + E'_A + E_B + E_C + E_D - E_Dirac(He+),
    Total    = Subtotal + E_R1 + E_R2 + E_LG.

-E_Dirac(He+) is exact: minus the alpha^6 coefficient of the Dirac 1s energy for Z = 2
(w2_formulas.dirac_1s_coefficient), which is 4. E_LG is the logarithmic term of P06 eq. (8); it is
proportional to <delta^3(r12)>, which is exactly zero for a triplet state (the table prints 0.0).
u of a sum is the sum of the u of its terms (PREREGISTRATION.md section 2: numerical error
estimates are combined linearly). The values and u are those the rules of the single rows give
today; when a row changes, this file is written again. The total is also given in MHz
(w2_formulas.mhz_per_unit(6), the constants of PYP21's Table 6 caption), for the row
'alpha^6, (m/M)^0' of that table.
"""

import json
import pathlib
import sys
from decimal import Decimal

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w2_formulas  # noqa: E402

def ea_prime_source():
    """The file with the project's E'_A row: the sum with two terms taken out (ea_prime_ee_23S.json)
    as soon as its rule gives a value, else the sum with one term (ea_prime_23S.json). Decided in
    run 8 before any row of the first existed (docstring of ea_prime_ee_23S.py, NOTES.md 14c).
    Run 9: the sum with three terms taken out (ea_prime_third_23S.json) instead, if and only if its
    rule gives a value whose u is smaller than the u of both older values. Decided before any of its
    production rows existed (docstring of ea_prime_third_23S.py, NOTES.md 15c)."""
    import ea_prime_third_23S as third
    if third.STORE.exists() and third.is_project_row():
        return third.STORE.name
    path = HERE / "ea_prime_ee_23S.json"
    if path.exists() and "values" in json.loads(path.read_text()):
        return "ea_prime_ee_23S.json"
    return "ea_prime_23S.json"


def terms():
    return [("E_Q", "eq_23S.json", "E_Q"), ("E'_A", ea_prime_source(), "EA_prime"),
            ("E_B", "spin_second_order_23S.json", "E_B"), ("E_C", "spin_second_order_23S.json", "E_C"),
            ("E_D", "ed_23S.json", "E_D")]


RADIATIVE = [("E_R1", "first_order_23S.json", "E_R1"), ("E_R2", "first_order_23S.json", "E_R2")]


def read(filename, key):
    data = json.loads((HERE / filename).read_text())
    return Decimal(data["values"][key]), Decimal(data["u"][key])


def totals():
    dirac = -w2_formulas.dirac_1s_coefficient(6).subs(w2_formulas.Z, 2)
    if dirac != 4:
        raise ValueError("the alpha^6 coefficient of the Dirac 1s energy for Z = 2 should be -4")
    TERMS = terms()
    parts = {label: read(filename, key) for label, filename, key in TERMS + RADIATIVE}
    subtotal = sum(parts[label][0] for label, *_ in TERMS) + Decimal(int(dirac))
    u_subtotal = sum(parts[label][1] for label, *_ in TERMS)
    total = subtotal + sum(parts[label][0] for label, *_ in RADIATIVE)
    u_total = u_subtotal + sum(parts[label][1] for label, *_ in RADIATIVE)
    return parts, subtotal, u_subtotal, total, u_total


def main():
    parts, subtotal, u_subtotal, total, u_total = totals()
    mhz = Decimal(str(sp.N(w2_formulas.mhz_per_unit(6), 20)))
    data = {"label": "helium 2^3S, m alpha^6, infinite nuclear mass: subtotal and total in the layout of P06 Table II, "
                     "from the committed rows (estimates; u added linearly; -E_Dirac(He+) = 4 exactly, E_LG = 0 exactly "
                     "for a triplet state); the total also in MHz; written by e6_total_23S.py",
            "terms": {label: {"value": str(v), "u": str(u)} for label, (v, u) in parts.items()},
            "EA_prime_source": ea_prime_source(),
            "MHz_per_unit": str(mhz),
            "values": {"E6_subtotal": f"{subtotal:.9f}", "E6_total": f"{total:.9f}", "E6_MHz": f"{total * mhz:.6f}"},
            "u": {"E6_subtotal": f"{u_subtotal:.2e}", "E6_total": f"{u_total:.2e}", "E6_MHz": f"{u_total * mhz:.2e}"}}
    (HERE / "e6_total_23S.json").write_text(json.dumps(data, indent=1) + "\n")
    print(json.dumps({"values": data["values"], "u": data["u"]}))


if __name__ == "__main__":
    main()
