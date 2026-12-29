"""W5 stage D9, part 3: E_VP for helium triplet states from our own operators, written in the operator basis
Q_1 ... Q_63 of PYP21's Table 4.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, D9: "conversion to PYP21's Q basis"; section 17f
item 2). Exact (SymPy). No printed coefficient is used; compare_d9c.py compares the result with PYP21 (lines 389-404)
after this output is pushed.

E_VP = E_Ue^en + E_WK^en + E_VP^ee, in units of alpha^7 m, written as (1/pi) {sum_k c_k Q_k + ...} + E_VP^sec with
E_VP^sec = -(2/(15 pi)) S_HR. Our pieces:
  - E_Ue^en = E_sec^en + <H_L^en> + E_H^en = -(2/(15 pi)) {S_HR + X1 + sum over both electrons of [X pi Z delta(r1)
    + Y p1 pi Z delta(r1) p1 + the leftover operators]}:
      the prefactor -2/(15 pi) and X1 from stage D3 part 1 (d3_second_order.json) and part 2b (d3_x3.json);
      the leftover in 3D, with its delta coefficient, from stage D3 part 2b (d3_x3.json, "leftover_3d_VP", which uses
      stage D3 part 2a's conversion of [Z^2/r^4]_eps and its ln alpha);
      H_L^en's X_L and Y_L from stage D8 part 2b (d8_vp_en_assembly.json; its own operator, not its printed input);
      E_H^en from stage D8 part 2a (d8_vp_highenergy.json).
  - E_VP^ee = (26/63) <p delta^3(r) p>, p = (p1 - p2)/2, from stage D8 part 1 (d8_vp_lowenergy.json; VP3).
  - E_WK^en = (19/45 - pi^2/27) <Z^3 delta^3(r1) + Z^3 delta^3(r2)>: a hydrogenic input (Wichmann-Kroll), the value
    that task C8 checked against CODATA 2022, YPP19 and EGS01 (imported from helium/checks/c8/c8_hydrogenic.py).
The conversion uses only the definitions of Table 4 (PYP21 lines 754-826, as named in Q_DEFS below) and the symmetry
of |psi|^2 under 1 <-> 2 (so <O(1,2)> = <O(2,1)> on the 2^3S and 2^3P states). The 1/eps poles must cancel.

Output: helium/w5/d9_vp_qbasis.json and d9_vp_qbasis_output.txt.
Run:  python helium/w5/d9_vp_qbasis.py   (a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
import c8_hydrogenic as c8  # noqa: E402  (the Wichmann-Kroll constant, as C8 checked it)

Z, E0, E4, eps, alpha = sp.symbols("Z E0 E4 epsilon alpha")
Ev = sp.Symbol("Q7")            # <1/r> = Q_7
s1, s2, s12 = sp.symbols("s1 s2 s12")   # 1/r1, 1/r2, 1/r

# Table 4's operators used here (PYP21 lines 754-826), as monomials in 1/r1, 1/r2, 1/r or as named operators
Q_DEFS = {
    "Q1": "4 pi delta^3(r1)", "Q3": "4 pi delta^3(r1)/r2", "Q4": "4 pi delta^3(r1) p2^2", "Q6T": "4 pi p delta^3(r) p",
    "Q7": "1/r", "Q11": "1/r1^2", "Q12": "1/(r1 r2)", "Q13": "1/(r1 r)", "Q14": "1/(r1 r2 r)", "Q15": "1/(r1^2 r2)",
    "Q16": "1/(r1^2 r)", "Q17": "1/(r1 r^2)", "Q21": "p2^2/r1^2", "Q22": "p1 (1/r1^2) p1",
    "Q24": "p1^i (r^i r^j + delta^ij r^2)/(r1 r^3) p2^j", "Q28": "p1^2 (1/r1) p2^2", "Q51": "4 pi p1 delta^3(r1) p1",
    "Q53": "1/r1", "Q57": "1/r1^4",
}
# monomials s1^a s2^b s12^c -> Q (with 1 <-> 2 symmetry: a and b may be swapped)
MONO = {(1, 0, 0): "Q53", (0, 0, 1): "Q7", (2, 0, 0): "Q11", (1, 1, 0): "Q12", (1, 0, 1): "Q13", (1, 1, 1): "Q14",
        (2, 1, 0): "Q15", (2, 0, 1): "Q16", (1, 0, 2): "Q17", (4, 0, 0): "Q57"}


def mono_to_Q(expr):
    """A polynomial in s1, s2, s12 (coefficients free of them) -> {Q: coefficient}, using <f(1,2)> = <f(2,1)>."""
    out = {}
    poly = sp.Poly(sp.expand(expr), s1, s2, s12)
    for (a, b, c), coef in poly.terms():
        key = (a, b, c) if (a, b, c) in MONO else (b, a, c)
        if key not in MONO:
            raise KeyError(f"no Table 4 operator for 1/(r1^{a} r2^{b} r^{c})")
        out[MONO[key]] = sp.expand(out.get(MONO[key], 0) + coef)
    return out


def addto(acc, d, factor=1):
    for k, v in d.items():
        acc[k] = sp.expand(acc.get(k, 0) + factor * v)


def main():
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    d3 = json.loads((HERE / "d3_second_order.json").read_text())
    x3 = json.loads((HERE / "d3_x3.json").read_text())
    hl = json.loads((HERE / "d8_vp_en_assembly.json").read_text())
    he = json.loads((HERE / "d8_vp_highenergy.json").read_text())
    lo = json.loads((HERE / "d8_vp_lowenergy.json").read_text())
    log("W5 stage D9 part 3: E_VP of helium triplet states from our own operators, in PYP21's Q basis (exact)")
    log("Nothing here is compared with a printed coefficient; compare_d9c.py does that after this output is pushed.")
    log("")
    pref = sp.sympify(d3["D_coefficients"]["SHR_coefficient_VP_times_pi"])     # -2/15: E = (pref/pi) {...}
    loc = {"E0": E0, "E4": E4, "Ev_inv_r": Ev, "inv_r_avg": Ev, "epsilon": eps, "alpha": alpha, "Z": Z,
           "inv_r2": s2, "p2sq": sp.Symbol("p2sq")}
    left = {k: sp.sympify(v, locals=loc) for k, v in x3["leftover_3d_VP"].items()}
    X1 = sp.sympify(x3["X1"], locals=loc)
    # the bracket {...} of E_Ue^en, as {Q: coefficient}; per-electron terms are doubled (1 <-> 2)
    B = {}
    # X1 = E4 (2 <1/r> - 4 E0): scalar terms (not doubled)
    B["E0 E4"] = sp.expand(X1).coeff(E0) / E4
    B["E4 Q7"] = sp.expand(X1).coeff(Ev) / E4
    # delta terms: X pi Z delta(r1) with X from the leftover (sec), H_L^en and E_H^en
    p2sq = sp.Symbol("p2sq")
    X_sec = left["pi Z delta(r1)"] + left["pi Z delta(r1)/r2"] * s2 + left["Z^2 pi Z delta(r1)"] * Z**2
    X_L = sp.sympify(hl["X_L"], locals=loc)
    Y_L = sp.sympify(hl["Y_L"])
    coefH = sum(sp.sympify(he[k]["finite"]) + sp.sympify(he[k]["pole"]) / eps for k in ("E_H1", "E_H2"))
    X_H = sp.expand(coefH * Z**2 / pref)       # (pref/pi) X_H pi Z delta = coefH Z^3 delta
    X = sp.expand(X_sec + X_L + X_H)
    log(f"delta coefficient X (per electron): sec {sp.expand(X_sec)}; H_L {X_L}; H_E {X_H}")
    log(f"  sum X = {X}; its 1/eps part: {sp.simplify(X.coeff(eps, -1))}")
    assert sp.simplify(X.coeff(eps, -1)) == 0
    X = sp.expand(X - X.coeff(eps, -1) / eps)
    # pi Z delta(r1) = (Z/4) Q1; with 1/r2 -> Q3, with p2^2 -> Q4; doubled
    Xd = sp.Poly(X, s2, p2sq)
    for (a, b), coef in Xd.terms():
        q = {(0, 0): "Q1", (1, 0): "Q3", (0, 1): "Q4"}[(a, b)]
        addto(B, {q: 2 * coef * Z / 4})
    addto(B, {"Q51": 2 * Y_L * Z / 4})               # Y p1 pi Z delta p1 = Y (Z/4) Q51
    # the multiplicative leftover: u1^2 Z/r1 + 2 u1 Z^2/r1^2 - Y1's multiplicative part, and Z^2/r1^4 (cutoff)
    u1 = E0 + Z * s2 - s12
    mult = (left["u1^2 Z/r1"] * u1**2 * Z * s1 + left["u1 Z^2/r1^2"] * u1 * Z**2 * s1**2
            + left["Y1"] * (E0 + Z * s2 - s12) * Z**2 * s1**2 + left["Z^2/r1^4 (cutoff)"] * Z**2 * s1**4)
    addto(B, mono_to_Q(2 * mult))
    # Y1's derivative parts: -(p2^2/2) Z^2/r1^2 - (1/2) p1 Z^2/r1^2 p1, times left["Y1"], doubled
    addto(B, {"Q21": 2 * left["Y1"] * (-sp.Rational(1, 2)) * Z**2, "Q22": 2 * left["Y1"] * (-sp.Rational(1, 2)) * Z**2})
    addto(B, {"Q28": 2 * left["p1^2 (Z/r1) p2^2"] * Z})
    addto(B, {"Q24": 2 * left["p1^i (Z/r1) X^ij p2^j"] * Z})
    # E_Ue^en = (pref/pi) {S_HR + B}: the coefficients of (1/pi) {...}
    coef = {k: sp.expand(pref * v) for k, v in B.items() if sp.expand(v) != 0}
    # Wichmann-Kroll: (19/45 - pi^2/27) Z^3 <delta(r1) + delta(r2)> = (1/pi) (19/45 - pi^2/27) (Z^3/2) Q1
    wk = sp.expand(c8.WK_CODATA22 * Z**3 / 2)
    assert sp.simplify(c8.WK_CODATA22 - c8.WK_EGS01) == 0 and sp.simplify(c8.WK_CODATA22 - c8.WK_YPP19) == 0
    coef_wk = dict(coef)
    addto(coef_wk, {"Q1": wk})
    # electron-electron: (26/63) <p delta^3(r) p> = (1/pi) (26/63)/4 Q6T
    cee = sp.Rational(lo["ee_pdp_coefficient_alpha2_total"])
    addto(coef_wk, {"Q6T": cee / 4})
    # group the Q1 coefficient as PYP21 writes it: (... ) Z Q1
    q1 = sp.expand(coef_wk["Q1"] / Z)
    log("")
    log("E_VP = (1/pi) { sum of the terms below } + E_VP^sec, E_VP^sec = (" + str(pref) + "/pi) S_HR")
    order = ["E0 E4", "Q1", "Q3", "Q4", "Q6T", "E4 Q7", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q21", "Q22",
             "Q24", "Q28", "Q51", "Q53", "Q57"]
    for k in order:
        if k in coef_wk:
            v = coef_wk[k]
            log(f"  {str(sp.factor(v) if k != 'Q1' else v):<60} {k}   ({Q_DEFS.get(k.split()[-1], 'scalar')})")
    extra = set(coef_wk) - set(order)
    assert not extra, extra
    log(f"  Q1 as (..) Z Q1: {q1}")
    log("")
    log(f"Pieces: the S_HR prefactor {pref}/pi (D3 part 1); the e-e coefficient {cee} (D8 part 1, VP3); the WK constant"
        f" {c8.WK_CODATA22} (hydrogenic input, C8).")
    res = {"stage": "D9 part 3", "units": "alpha^7 m; E_VP = (1/pi){sum_k c_k Q_k} + E_VP^sec, E_VP^sec = (pref/pi) S_HR;"
                                          " Q7 = <1/r>, E0, E4 = E^(4) as numbers",
           "pref_SHR_times_pi": str(pref), "coefficients": {k: str(coef_wk[k]) for k in order if k in coef_wk},
           "Q1_over_Z": str(q1), "without_WK_and_ee": {k: str(v) for k, v in coef.items()},
           "delta_coefficient_X": str(X), "Q_definitions": Q_DEFS,
           "inputs": ["d3_second_order.json", "d3_x3.json", "d8_vp_en_assembly.json (X_L, Y_L)",
                      "d8_vp_highenergy.json", "d8_vp_lowenergy.json", "C8: WK constant"]}
    (HERE / "d9_vp_qbasis.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d9_vp_qbasis_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
