"""N2, run 7: assemble T_N(2^3S) from the committed outputs of runs 1-7 and compare it with the two windows.

Exploratory (DEVIATIONS.md D-007). ESTIMATE: every input is an estimate with its own u (or exact); u(T_N) is their
linear sum (PREREGISTRATION.md section 2). No new physics here: the script only reads the committed output files,
so the sum cannot drift from them.

T_N = T_N(E_exch) + T_L,cross, T_L,cross = E_L2,B + E_L1,ee + E_L3,cross + E_L2,1b + E_L1,1b (all Z^5 coefficients in
units of m alpha^2 (Z alpha)^5, RBL22's beta_L convention; NOTES.md sections 1-9).

Windows (RV1, reviews/RV1/F_overall/FINDINGS.md section 3.5; read, not recomputed here):
  model picture      T_N = 0.50 .. 0.54 (all-order N data minus RV1's retardation model; its upper end is the model
                     scaled to the whole three-body logarithm, y_N - 1.1 x model = 0.5366(2));
  polynomial picture T_N = 0.31 .. 0.33 (plain polynomial extrapolation of the all-order N data).
The self-energy group is the mirror image: T_SE = T - T_VP - T_N, with T = 2.7780 (YPP23, n2_groups_output.txt) and the
all-order SE intercepts with the VP share of the alpha^8 log moved out (n2_vp_data_output.txt).

Run: python helium/derivation/n2/n2_tn_assembly.py
"""

import pathlib
import re

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
DPS = 30   # used through mp.workdps, so importing this module never changes mpmath's global precision


def grab(fname, pattern):
    text = (HERE / fname).read_text()
    m = re.search(pattern, text)
    if not m:
        raise ValueError(f"{fname}: pattern not found: {pattern}")
    return [mp.mpf(g) for g in m.groups()]


def pieces():
    with mp.workdps(DPS):
        return _pieces()


def _pieces():
    out = []
    v, u = grab("n2_groups_output.txt", r"T_N\(E_exch\) = \+?(\S+) \(u (\S+)\)")
    out.append(("T_N(E_exch), PYP21's E_exch at Z^5 (run 1)", v, u))
    v, u = grab("n2_l2b_cross_output.txt", r"central \(sub = 3, range-extrapolated\): E_L2,B = (\S+), u = (\S+) ")
    out.append(("E_L2,B, two-body current, leading order (run 2)", v, u))
    v, u = grab("n2_l1ee_cross_output.txt", r"central \(largest basis\): E_L1,ee,cross = (\S+), u = (\S+) ")
    out.append(("E_L1,ee, e-e Breit operators, leading order (run 4)", v, u))
    v, = grab("n2_l3first_cross_output.txt", r"E\. Result \(ESTIMATE\): E_L3,cross = (\S+) ")
    u, = grab("n2_l3first_cross_output.txt", r"u = max \|variant - central\| = (\S+) ")
    out.append(("E_L3,cross, retardation, first order (run 5)", v, u))
    v, = grab("n2_l2a_cross_output.txt", r"E\. Result \(ESTIMATE\): E_L2,1b,cross = (\S+) ")
    u, = grab("n2_l2a_cross_output.txt", r"the largest deviation from the central value is (\S+) ")
    out.append(("E_L2,1b, one-body current, first order (run 6)", v, u))
    v, u = grab("n2_l1b_cross_output.txt", r"G\. Result \(ESTIMATE\): E_L1,1b,cross = (\S+) \(u (\S+)\)")
    out.append(("E_L1,1b, one-body Breit terms, first order (run 7)", v, u))
    return out


def main():
    with mp.workdps(DPS):
        return _main()


def _main():
    lines = []

    def w(s):
        lines.append(s)
        print(s)
    w("N2 run 7: T_N(2^3S) assembled from the committed outputs. Exploratory (D-007); ESTIMATE (u = linear sum).")
    w("Units: m alpha^2 (Z alpha)^5, the Z^5 (1/Z^1) coefficient; RBL22's beta_L convention.")
    w("")
    ps = pieces()
    for (name, v, u) in ps:
        w(f"   {name:58s} {mp.nstr(v, 10):>16}   u {mp.nstr(u, 2)}")
    TN = mp.fsum(v for (_, v, _) in ps)
    uN = mp.fsum(u for (_, _, u) in ps)
    TLc = mp.fsum(v for (_, v, _) in ps[1:])
    q1 = mp.mpf("0.358098622")  # Q1_0/(2 pi), n2_groups_output.txt
    w("")
    w(f"T_L,cross = {mp.nstr(TLc, 8)}  (beta_L1,cross = T_L,cross/(Q1_0/2pi) = {mp.nstr(TLc / q1, 6)})")
    w(f"T_N = {mp.nstr(TN, 8)}  (u {mp.nstr(uN, 2)}; the largest input u is E_L3,cross's)")
    w("")
    model, model_top, model_top_u = (mp.mpf("0.50"), mp.mpf("0.54")), mp.mpf("0.5366"), mp.mpf("0.0002")
    poly = (mp.mpf("0.31"), mp.mpf("0.33"))
    w("Comparison (windows from RV1 FINDINGS.md 3.5, read):")
    w(f"   model window {mp.nstr(model[0], 3)}..{mp.nstr(model[1], 3)}: T_N - upper edge = {mp.nstr(TN - model[1], 3)}"
      f" = {mp.nstr((TN - model[1]) / uN, 3)} u; against the model scaled to the whole three-body log, 0.5366(2):"
      f" {mp.nstr(TN - model_top, 3)} (U = {mp.nstr(uN + model_top_u, 2)}, {mp.nstr((TN - model_top) / (uN + model_top_u), 3)} U)")
    w(f"   polynomial window {mp.nstr(poly[0], 3)}..{mp.nstr(poly[1], 3)}: T_N - upper edge = {mp.nstr(TN - poly[1], 3)}"
      f" = {mp.nstr((TN - poly[1]) / uN, 4)} u")
    T, uT = mp.mpf("0.3211") + mp.mpf("2.456915"), mp.mpf("0.0004")
    TVP, uVP = grab("n2_groups_output.txt", r"T_VP = \+?(\S+) \(u (\S+)\)")
    TSE = T - TVP - TN
    f2, f2u = grab("n2_vp_data_output.txt", r"SE with the VP share moved out\s+F2 intercept \+?(\S+) \+- (\S+)")
    f3, f3u = grab("n2_vp_data_output.txt", r"SE with the VP share moved out\s+F3 intercept \+?(\S+) \+- (\S+)")
    w("")
    w(f"Mirror: T_SE = T - T_VP - T_N = {mp.nstr(T, 7)} - {mp.nstr(TVP, 6)} - {mp.nstr(TN, 6)} = {mp.nstr(TSE, 6)}"
      f" (u {mp.nstr(uT + uVP + uN, 2)}); all-order SE polynomial intercepts (VP share moved out): quadratic"
      f" {mp.nstr(f2, 6)}({mp.nstr(f2u, 1)}), cubic {mp.nstr(f3, 6)}({mp.nstr(f3u, 1)}).")
    w(f"   T_SE lies between them: {bool(min(f2, f3) <= TSE <= max(f2, f3))}. In the polynomial picture T_SE would be"
      f" {mp.nstr(T - TVP - poly[1], 4)}..{mp.nstr(T - TVP - poly[0], 4)}.")
    w("")
    w("Log constants D of the cross pieces at Z^5 (RBL22 normalisation), for a later global check (not a test here):")
    ds = [("D_2b,cross (run 2, exact)", grab("n2_l2b_cross_output.txt", r"exact D_2b,cross\(LO\) = .* = (\S+)")[0]),
          ("D_L1,ee (run 4, -Q6T_0/2)", grab("n2_l1ee_cross_output.txt", r"log constant D_ver \+ D_pwf = (\S+);")[0]),
          ("D_L3,cross (run 5, target)", grab("n2_l3first_cross_output.txt", r"target D of the cross part at Z\^5: .* = (\S+)")[0]),
          ("D_L2,1b (run 6, exact)", grab("n2_l2a_cross_output.txt", r"\(v\) D_target = .* = (\S+); quadrature")[0]),
          ("D_L1,1b (runs 6-7, 0 exactly)", mp.mpf(0))]
    for (name, v) in ds:
        w(f"   {name:34s} {mp.nstr(v, 10):>16}")
    tot = mp.fsum(v for (_, v) in ds)
    need, = grab("n2_cross_logs_output.txt", r"3 pi c_L \(Z Q3, Q62, Q18 part\) = (\S+)")
    w(f"   sum = {mp.nstr(tot, 8)}; run 2's 3 pi c_L for the Z Q3, Z Q62, Z Q18 part = {mp.nstr(need, 6)};"
      f" remainder {mp.nstr(tot - need, 4)}, to be accounted for by the e-e operators (Q6T, Q10), whose log pattern run 2"
      f" left open.")
    (HERE / "n2_tn_assembly_output.txt").write_text("\n".join(lines) + "\n")
    return TN, uN


if __name__ == "__main__":
    main()
