"""R3c (blind checker), run 22: E_vii of PYP16's alpha^6 m^2/M correction for helium 2³S, its He⁺(1s) part, and the row
He(2³S) minus He⁺(1s), formed as NOTES.md 8ag fixes (pushed in 0f3f653 before anything here was computed).

PYP16 = arXiv:1610.04060v1 (`herecoil.tex`): eq. label `Evii`, E_vii = <delta_M H_8 + delta_M H_9> + delta_M <H_10 + H_11>, with
delta_M <X> = 2 <(P^2/2)(E - H)'^-1 X> (eq. label `10`) and H_k = c_k [delta(r1) + delta(r2)] (eq. labels `55` to `58`).
c_8 and c_9 in the forms that reproduce hydrogen (NOTES.md 7a: the printed ones times pi); c_10 and c_11 as printed.
With P^2/2 = T + p1.p2 and the dilation of 8l, delta_M D = dD - 3 D, where D = sum_a <delta^3(r_a)>:

    E_vii(2³S)    = (c8 + c9) D + (c10 + c11)(dD - 3 D),
    E_vii(He⁺ 1s) = (c8 + c9 - 3 c10 - 3 c11) Z^3/pi       (one electron: P^2/2 = T, delta_M <delta^3> = -3 Z^3/pi).

The He⁺ part is checked in SymPy (`ion_check`) against the m/M-linear part of CODATA 2006's hydrogen terms (arXiv:0801.0028v1,
`main.tex`): D_60 and the radiative recoil are first order in m/M; A_50 (a term of F(Z alpha)), V_50 (eq. label `eq:vacpol`)
and B_40 (S states, eq. label `eq:b40`, first line) carry the reduced-mass factor (m_r/m_e)^3 (its text after the G_SE
paragraph, after the vacuum-polarization table, and after the two-photon fine-structure paragraph).

Units: m alpha^6 per unit m/M (alpha^6 m^2/M). Inputs: D = Q1/(2 pi) (run 1, S(16), results_m6.json) and dD (rule MR5-2,
out/m5r_rule2.json). u = |dE/dD| u_D + |dE/d dD| u_dD; the coefficients are exact. An estimate. It reads no published value and
no lead value.

Run from the repository root:  python helium/checks/r3c/e7_row.py   (-> out/e7_row.json)
"""
import json
import os

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
mp.mp.dps = 30
ZS = sp.Symbol("Z", positive=True)
x = sp.Symbol("x")              # m/M
ln2, z3, pi = sp.log(2), sp.zeta(3), sp.pi


def coeffs(form="hydrogen", Zv=ZS):
    """c_8 .. c_11, the coefficients of [delta(r1) + delta(r2)] in units of m alpha^6 (per unit m/M for c_8, c_9).
    form = 'hydrogen': c_8, c_9 times pi (NOTES.md 7a), the value's form; 'printed': as printed in PYP16 v1."""
    f = pi if form == "hydrogen" else sp.Integer(1)
    if form not in ("hydrogen", "printed"):
        raise ValueError(form)
    return {
        "c8": f * Zv ** 3 * (4 * ln2 - sp.Rational(7, 2)),
        "c9": f * Zv ** 2 * (sp.Rational(35, 36) - sp.Rational(448, 27) / pi ** 2 - 2 * ln2 + 6 * z3 / pi ** 2),
        "c10": pi * Zv ** 2 * (sp.Rational(139, 32) - 2 * ln2 + sp.Rational(5, 48)),
        "c11": Zv / pi * (-sp.Rational(4358, 1296) - sp.Rational(10, 27) * pi ** 2 + sp.Rational(3, 2) * pi ** 2 * ln2
                          - sp.Rational(9, 4) * z3),
    }


def ion_sym(form="hydrogen", dilation=-3):
    """E_vii(He⁺ 1s) as a SymPy expression in Z; dilation is the coefficient of <delta^3> in delta_M <delta^3> (-3 is right;
    other values are controls)."""
    c = coeffs(form)
    return (c["c8"] + c["c9"] + dilation * (c["c10"] + c["c11"])) * ZS ** 3 / pi


def hydrogen_linear():
    """The m/M-linear part (units m alpha^6) of CODATA 2006's 1s terms that H_8 .. H_11 stand for: x Z^6 D_60 +
    x Z^5 [6 zeta(3) - 2 pi^2 ln 2 + 35 pi^2/36 - 448/27]/pi^2 + (m_r/m)^3 [Z^5 (A_50 + V_50)/pi + Z^4 B_40/pi^2], with
    m_r/m = 1/(1 + x) (the same constants as check_contact.hydrogen)."""
    D60 = 4 * ln2 - sp.Rational(7, 2)
    A50 = (sp.Rational(139, 32) - 2 * ln2) * pi
    V50 = sp.Rational(5, 48) * pi
    B40 = sp.Rational(3, 2) * pi ** 2 * ln2 - sp.Rational(10, 27) * pi ** 2 - sp.Rational(2179, 648) - sp.Rational(9, 4) * z3
    rr = (6 * z3 - 2 * pi ** 2 * ln2 + sp.Rational(35, 36) * pi ** 2 - sp.Rational(448, 27)) / pi ** 2
    E = x * ZS ** 6 * D60 + x * ZS ** 5 * rr + (1 + x) ** -3 * (ZS ** 5 * (A50 + V50) / pi + ZS ** 4 * B40 / pi ** 2)
    return sp.diff(E, x).subs(x, 0)


def ion_check():
    """0 when the He⁺ part of 8ag equals the hydrogen m/M-linear part; the controls (printed c_8, c_9; no dilation; the
    wrong sign) must not be 0."""
    h = hydrogen_linear()
    return {"value_form": sp.simplify(ion_sym("hydrogen") - h),
            "control_printed": sp.simplify(ion_sym("printed") - h),
            "control_no_dilation": sp.simplify(ion_sym("hydrogen", 0) - h),
            "control_plus3": sp.simplify(ion_sym("hydrogen", 3) - h)}


def num(c, Zv=2):
    return {k: mp.mpf(str(sp.N(v.subs(ZS, Zv), 40))) for k, v in c.items()}


def parts(D, dD, form="hydrogen", Zv=2):
    """The four parts of E_vii for an atom with D = sum_a <delta^3(r_a)> and dD = 2<p1.p2 (E - H)'^-1 sum_a delta^3(r_a)>."""
    c = num(coeffs(form), Zv)
    D, dD = mp.mpf(D), mp.mpf(dD)
    dMD = dD - 3 * D
    p = {"<dM H8>": c["c8"] * D, "<dM H9>": c["c9"] * D, "dM<H10>": c["c10"] * dMD, "dM<H11>": c["c11"] * dMD}
    p["E_vii"] = sum(p.values())
    return p


def ion_parts(form="hydrogen", Zv=2):
    """He⁺(1s): one electron, D = Z^3/pi, dD = 0."""
    return parts(mp.mpf(Zv) ** 3 / mp.pi, 0, form, Zv)


def row(D, dD, uD, udD, form="hydrogen", Zv=2):
    """E_vii(2³S), E_vii(He⁺ 1s), their difference, and u (linear in D and dD, exact coefficients)."""
    c = num(coeffs(form), Zv)
    he = parts(D, dD, form, Zv)
    io = ion_parts(form, Zv)
    dE_dD = c["c8"] + c["c9"] - 3 * (c["c10"] + c["c11"])
    dE_ddD = c["c10"] + c["c11"]
    cD, cdD = abs(dE_dD) * mp.mpf(uD), abs(dE_ddD) * mp.mpf(udD)
    return {"He": he, "HeII": io, "row": he["E_vii"] - io["E_vii"], "u": cD + cdD, "u_contrib": {"D": cD, "dD": cdD},
            "dE_dD": dE_dD, "dE_ddD": dE_ddD}


def main():
    chk = ion_check()
    if chk["value_form"] != 0 or any(chk[k] == 0 for k in chk if k.startswith("control")):
        raise SystemExit(f"He⁺ check failed: {chk}")
    with open(os.path.join(HERE, "results_m6.json")) as fh:
        q1 = json.load(fh)["Q1 = <4 pi delta(r1)>"]
    with open(os.path.join(OUT, "m5r_rule2.json")) as fh:
        mr = json.load(fh)
    if mr["outcome"] != "value":
        raise SystemExit("rule MR5-2 gave no value")
    D, uD = mp.mpf(q1["value"]) / (2 * mp.pi), mp.mpf(q1["u"]) / (2 * mp.pi)
    dD, udD = mp.mpf(mr["values"]["dD"]), mp.mpf(mr["u"]["dD"])
    nf = lambda v: mp.nstr(v, 12)  # noqa: E731
    out = {"how": "E_vii of PYP16 (arXiv:1610.04060v1, eq. label Evii), units m alpha^6 per unit m/M, by NOTES.md 8ag; "
                  "an estimate",
           "inputs": {"D": nf(D), "u_D": nf(uD), "dD": nf(dD), "u_dD": nf(udD), "Z": 2},
           "ion_check": {k: str(v) for k, v in chk.items()}}
    for form in ("hydrogen", "printed"):
        r = row(D, dD, uD, udD, form)
        key = "value" if form == "hydrogen" else "alternative_printed_c8_c9_not_a_value"
        out[key] = {"E_vii(2³S)": nf(r["He"]["E_vii"]), "u": nf(r["u"]),
                    "parts(2³S)": {k: nf(v) for k, v in r["He"].items() if k != "E_vii"},
                    "E_vii(He⁺ 1s)": nf(r["HeII"]["E_vii"]),
                    "parts(He⁺ 1s)": {k: nf(v) for k, v in r["HeII"].items() if k != "E_vii"},
                    "row He(2³S) - He⁺(1s)": nf(r["row"]), "u_row": nf(r["u"]),
                    "u_contrib": {k: nf(v) for k, v in r["u_contrib"].items()},
                    "dE/dD": nf(r["dE_dD"]), "dE/d(dD)": nf(r["dE_ddD"])}
    with open(os.path.join(OUT, "e7_row.json"), "w") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))
    return out


if __name__ == "__main__":
    main()
