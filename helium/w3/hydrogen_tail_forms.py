"""Task W3, run 1 (exploratory by-product of step 2): the first terms of the large-k tail of the
hydrogen-like 1s integrands, as closed forms **recognized numerically**, not derived.

    python helium/w3/hydrogen_tail_forms.py            # writes hydrogen_tail_forms_output.txt

What it is. `hydrogen_el_rule.py` fits, beyond the constants G to D of YPP18 (arXiv:1808.00806v3),
the remainder

    w_i(k) = k P_Li(k) - [G_i k^2 + F_i k + A_i + B_i/sqrt(k) + (C_i ln k + D_i)/k]

with powers of x = k^(-1/2) and L = ln k, and stores the first three coefficients of each fit in
`hydrogen_el_Z1.json` and `hydrogen_el_Z2.json`. After the values of rule H were pushed and compared,
`mpmath.identify` was run once on the Z = 1 coefficients (run 1's notes, NOTES.md section 9). This
script states what it found and tests it against the stored fits of both charges:

    w_1 = Z^4 { y^3 [-2 sqrt2 l + sqrt2 (13/12 + pi^2/12 + (14/3) ln 2)] + y^4 [l^2 + ...] + ... }
    w_2 = Z^4 { y^3 sqrt2 (pi^2/6 - 1) + y^4 [2 l + ...] + ... }
    w_3 = Z^4 { -y^3 sqrt2 (10 + 4 pi^2/3) + y^4 [12 l + ...] + ... }

with y = (k/Z^2)^(-1/2) and l = ln(k/Z^2) (the scaling law k P_Li(k; Z) = Z^4 [k P_Li](k/Z^2; 1)).
In powers of x and L at charge Z: x^3 L^1 and x^3 L^0 carry Z^7, x^4 L^p carries Z^8, and l = L - ln Z^2
mixes the powers of L.

Status: **exploratory estimates**. A recognized form is a guess that fits the digits the fit gives
(10 to 17 here); it is not a derivation and is not used as one. Use: starting shapes for the tail
fits of helium (NOTES.md section 5, item 3), where the coefficients must again come out of a free
fit before any of them is fixed.
"""
from __future__ import annotations

import json
import os

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))


def forms(Z: int) -> dict:
    """The recognized coefficients of x^j L^p at charge Z, per part, as mpmath numbers."""
    mp.mp.dps = 30
    s2, ln2, pi2 = mp.sqrt(2), mp.log(2), mp.pi**2
    lz = mp.log(Z * Z)
    a1 = -2 * s2  # y^3 l in w_1
    a0 = s2 * (mp.mpf(13) / 12 + pi2 / 12 + mp.mpf(14) / 3 * ln2)  # y^3 in w_1
    return {
        1: {"x^3 L^1": Z**7 * a1, "x^3 L^0": Z**7 * (a0 - a1 * lz), "x^4 L^2": mp.mpf(Z**8)},
        2: {"x^3 L^0": Z**7 * s2 * (pi2 / 6 - 1), "x^4 L^1": mp.mpf(2 * Z**8)},
        3: {"x^3 L^0": -Z**7 * s2 * (10 + 4 * pi2 / 3), "x^4 L^1": mp.mpf(12 * Z**8)},
    }


def table() -> list[dict]:
    rows = []
    for Z in (1, 2):
        with open(os.path.join(HERE, "hydrogen_el_Z%d.json" % Z)) as fh:
            res = json.load(fh)
        f = forms(Z)
        for i in (1, 2, 3):
            lead = res["parts"]["E_L%d" % i]["tail_fit"]["leading"]
            for name, form in f[i].items():
                fit = mp.mpf(lead[name])
                rows.append({"Z": Z, "part": i, "term": name, "fit": fit, "form": form,
                             "rel": abs(fit - form) / abs(form)})
    return rows


def main() -> None:
    lines = ["Hydrogen-like 1s: first tail coefficients of w_i(k), stored fit (15 digits) against the recognized form",
             "(exploratory; recognized numerically, not derived; see the docstring of hydrogen_tail_forms.py)",
             "", "%2s %5s %-8s %22s %22s %10s" % ("Z", "part", "term", "fit", "recognized form", "rel. diff")]
    for r in table():
        lines.append("%2d %5s %-8s %22s %22s %10s" % (r["Z"], "E_L%d" % r["part"], r["term"], mp.nstr(r["fit"], 15),
                                                     mp.nstr(r["form"], 15), mp.nstr(r["rel"], 2)))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(HERE, "hydrogen_tail_forms_output.txt"), "w") as fh:
        fh.write(text)
    print(text, end="")


if __name__ == "__main__":
    main()
