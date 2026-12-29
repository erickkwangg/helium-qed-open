"""W5 stage D8, part 2c: the one-electron (hydrogen-like) limit of E_VP's Uehling electron-nucleus term, from our own
operators and our own hydrogenic values, for nS, n = 1 to 5.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, D8: "hydrogenic nS limit against the Uehling
alpha (Z alpha)^6 result (EGS01, as C8 checked)"; section 17f item 2). Exact (SymPy). No printed value is used;
compare_d8d.py compares the result with the known hydrogen result after this output is pushed.

E_Ue^en = E_sec^en + <H_L^en> + E_H^en (PYP21r's split, section 9), for one electron, in units of alpha^7 m:
  - E_sec^en = -(2/(15 pi)) [S_HR + X1 + leftover], the second-order term rewritten (stage D3 part 1: the factor
    -2/(15 pi) = 2 c with c = -(alpha/pi) m1, d3_second_order.json; S_HR(nS) exactly from stage D7 part 1,
    d7_hydrogen_shr.json; X1 and the leftover for one electron from stage D3 part 2b, d3_x3.json), with the
    d-dimensional [Z^2/r^4]_eps written as the cutoff operator plus delta terms (stage D3 part 2a, d3_ddim_r4.json:
    the pole, the constant with two loop factors pulled out, and the 8 ln alpha of the change of units);
  - <H_L^en>: stage D8 part 2b's operator (d8_vp_en_assembly.json) with electron 2 and the electron-electron terms
    absent, -(2/(15 pi)) [X_L <pi Z delta> + Y_L <p pi Z delta^d p>], and <p pi Z delta^d p> = 0 in dimensional
    regularization (stage D7 part 2a);
  - E_H^en: stage D8 part 2a's E_H1 + E_H2 (d8_vp_highenergy.json), coefficients of alpha^4 <Z^3 delta^d(r)>, with the
    same two loop factors pulled out.
Hydrogenic expectation values: stage D7 part 2a (d7_hydrogen_ops.json: Z^2/r^4 by its cutoff definition, Z^2/r^2,
p Z^2/r^2 p, pi Z delta^3(r)); E0 and E^(4) (the Dirac alpha^2 term) from stage D7 part 1; <Z/r> computed here from
sympy.physics.hydrogen (and checked against the virial theorem, -2 E0).

The result is written as E_Ue^en(nS) = (alpha (Z alpha)^6/(pi n^3)) m [V61 ln((Z alpha)^-2) + V60(nS)]: the script
checks that ln Z and ln alpha come only in the combination ln(Z alpha) and that the 1/eps poles cancel, then gives
V61 and V60 for n = 1 to 5.

Output: helium/w5/d8_vp_hydrogen.json and d8_vp_hydrogen_output.txt.
Run:  python helium/w5/d8_vp_hydrogen.py   (a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = Path(__file__).resolve().parent

Z = sp.Symbol("Z", positive=True)
eps, alpha, r = sp.Symbol("epsilon"), sp.Symbol("alpha", positive=True), sp.Symbol("r", positive=True)
E0s, E4s = sp.symbols("E0 E4")


def load(name):
    return json.loads((HERE / name).read_text())


def main():
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    d3 = load("d3_second_order.json")
    x3 = load("d3_x3.json")
    r4 = load("d3_ddim_r4.json")
    shr = load("d7_hydrogen_shr.json")
    ops = load("d7_hydrogen_ops.json")
    hl = load("d8_vp_en_assembly.json")
    he = load("d8_vp_highenergy.json")
    log("W5 stage D8 part 2c: the hydrogen-like limit of E_Ue^en (Uehling, electron-nucleus) from our own operators (exact)")
    log("Nothing here is compared with a printed or known value; compare_d8d.py does that after this output is pushed.")
    log("")
    # the prefactor: 2 c with c the coefficient of [P,[V,P]] in delta V^(1): -(2/15)/pi
    pref = sp.sympify(d3["D_coefficients"]["SHR_coefficient_VP_times_pi"]) / sp.pi
    log(f"Prefactor of [S_HR + X1 + leftover]: {pref}  (D3 part 1)")
    # one-electron leftover (D3 part 2b) and X1
    lo = {k: sp.sympify(v, locals={"E0": E0s}) for k, v in x3["one_electron"]["leftover_d_dim"].items()}
    X1 = sp.sympify(x3["one_electron"]["X1"], locals={"E0": E0s, "E4": E4s})
    assert set(lo) == {"pi Z delta(r)", "[Z^2/r^4]", "E0^2 Z/r", "E0 Z^2/r^2", "p Z^2/r^2 p"}, lo
    log(f"One-electron leftover (D3 part 2b): X1 = {X1}; {lo}")
    # [Z^2/r^4]_eps -> cutoff + (D_pole/eps + X_L[2] + shift ln alpha) Z^2 <pi Z delta>   (D3 part 2a)
    D_pole, X_L2 = sp.Rational(r4["D_pole"]), sp.Rational(r4["X_L"]["2"])
    shift = sp.Rational(r4["unit_change_shift"].split()[0])
    conv = D_pole / eps + X_L2 + shift * sp.log(alpha)
    log(f"[Z^2/r^4]_eps = Z^2/r^4 (cutoff) + ({conv}) Z^2 pi Z delta  (D3 part 2a, two loop factors)")
    # H_L^en, one electron: X_L with inv_r2 = p2sq = 0; Y_L <p pi Z delta^d p> = 0
    XL = sp.sympify(hl["X_L"], locals={"E0": E0s, "Z": Z}).subs({sp.Symbol("inv_r2"): 0, sp.Symbol("p2sq"): 0})
    YL = sp.sympify(hl["Y_L"])
    pdp = ops["p pi Z delta^d(r) p"]
    assert pdp.startswith("0"), pdp
    log(f"H_L^en, one electron (D8 part 2b): X_L = {XL}, Y_L = {YL} times <p pi Z delta^d p> = 0 (D7 part 2a)")
    # E_H^en: (E_H1 + E_H2) alpha^4 <Z^3 delta> -> in the bracket normalization: X_H = coef Z^2 / (pref pi)
    coefH = sum(sp.sympify(he[k]["finite"]) + sp.sympify(he[k]["pole"]) / eps for k in ("E_H1", "E_H2"))
    XH = sp.expand(coefH * Z**2 / (pref * sp.pi))
    log(f"E_H^en (D8 part 2a): ({coefH}) alpha^4 <Z^3 delta(r)> = pref x X_H <pi Z delta>, X_H = {XH}")
    log("")
    out = {}
    for st, vals in shr["states"].items():
        n = int(st[0])
        E0 = sp.sympify(vals["E0"], locals={"Z": Z})
        E4 = sp.sympify(vals["E4"], locals={"Z": Z})
        S_HR = sp.sympify(vals["S_HR"], locals={"Z": Z})
        ov = {k: sp.sympify(v, locals={"Z": Z}) for k, v in ops["states"][st].items() if not k.startswith("numeric")}
        assert sp.simplify(ov["E0"] - E0) == 0 and sp.simplify(ov["E4"] - E4) == 0
        # <Z/r> from the hydrogenic radial function
        Zr = sp.simplify(sp.integrate(R_nl(n, 0, r, Z) ** 2 * (Z / r) * r**2, (r, 0, sp.oo)))
        assert sp.simplify(Zr + 2 * E0) == 0
        dl = ov["pi Z delta^3(r)"]
        sub = {E0s: E0, E4s: E4}
        bracket = (S_HR + X1.subs(sub)
                   + lo["pi Z delta(r)"].subs(sub) * dl
                   + lo["[Z^2/r^4]"] * (ov["Z^2/r^4"] + conv * Z**2 * dl)
                   + lo["E0^2 Z/r"] * E0**2 * Zr
                   + lo["E0 Z^2/r^2"] * E0 * ov["Z^2/r^2"]
                   + lo["p Z^2/r^2 p"] * ov["p Z^2/r^2 p"]
                   + XL.subs(E0s, E0) * dl + YL * 0
                   + XH * dl)
        E = sp.expand(pref * bracket)
        pole = sp.simplify(E.coeff(eps, -1))
        Efin = sp.expand(E - E.coeff(eps, -1) / eps)
        # in units alpha (Z alpha)^6/(pi n^3) m: V61 ln((Z alpha)^-2) + V60
        u = sp.expand(sp.expand_log(Efin * sp.pi * n**3 / Z**6, force=True))
        cZ, ca = u.coeff(sp.log(Z)), u.coeff(sp.log(alpha))
        V60 = sp.simplify(sp.expand(u - cZ * sp.log(Z) - ca * sp.log(alpha)))
        assert sp.simplify(cZ - ca) == 0, (st, cZ, ca)
        V61 = sp.simplify(-ca / 2)
        out[st] = {"E_Ue_en_alpha7m": str(sp.simplify(Efin)), "pole": str(pole), "V61": str(V61), "V60": str(V60),
                   "V60_numeric": str(sp.N(V60, 20)), "pieces_of_bracket": {
                       "S_HR": str(S_HR), "X1": str(X1.subs(sub)), "<Z/r>": str(Zr)}}
        log(f"{st}: pole {pole}; ln Z and ln alpha in the combination ln(Z alpha): {sp.simplify(cZ - ca) == 0};"
            f" V61 = {V61}; V60 = {V60} = {sp.N(V60, 15)}")
    log("")
    log("E_Ue^en(nS) = alpha (Z alpha)^6/(pi n^3) m [V61 ln((Z alpha)^-2) + V60(nS)] (infinite nuclear mass).")
    res = {"stage": "D8 part 2c", "units": "V61, V60: coefficients of alpha (Z alpha)^6/(pi n^3) m; E_Ue_en_alpha7m in alpha^7 m",
           "prefactor": str(pref), "conversion_Z2_r4": str(conv), "X_L_one_electron": str(XL), "X_H": str(XH),
           "states": out,
           "inputs": ["d3_second_order.json", "d3_x3.json", "d3_ddim_r4.json", "d7_hydrogen_shr.json",
                      "d7_hydrogen_ops.json", "d8_vp_en_assembly.json", "d8_vp_highenergy.json"]}
    (HERE / "d8_vp_hydrogen.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d8_vp_hydrogen_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
