"""RV1 (reviewer's own check, exploratory, D-004): arithmetic on published numbers only.

Question: A1 treats E_exch as a term "with no He+ counterpart" and the hunt
then checked E_exch on its own (X1, H3).  How does E_exch compare with the part
of the *radiative* terms that is NOT a hydrogenic coefficient times the
electron density at the nucleus?

Method (no QED computed): for each term X of PYP21 Table 5 that has a He+ value,
    X_nc(state) = X(He, state) - X(He+ 1S) * [2 Q1(state) / 32],
where 2 Q1/(4 pi) = <delta(r1) + delta(r2)> and 32/(4 pi) = Z^3/pi * ... = 8/pi
is the He+ 1S density (Z = 2).  X_nc is the 'non-contact' two-electron part.

Inputs, read by the reviewer from the arXiv LaTeX source of PYP21
(arXiv:2103.01037v2, main.tex): Table 5 (label tab:ma7, lines 847-853) and
Table 4 (label oprsQ1, lines 754, 756, 808), all in units alpha^7 m (Table 5)
or atomic units (Table 4).  Uncertainties: last printed digit (+-0.0005) for
Table 5 entries without a printed uncertainty; E_L has 0.005 (2^3S), 0.010 (2^3P).
Everything below is exact rational arithmetic on those printed numbers.
"""
from fractions import Fraction as F
import math

T5 = {  # term: (2^3S, 2^3P, He+ 1S)
    "E_L":    ("-804.306", "-767.828", "-785.107"),
    "E_SE":   ("-379.061", "-359.257", "-367.554"),
    "E_VP":   ("-36.094",  "-34.381",  "-34.716"),
    "E_rad2": ("-72.471",  "-69.096",  "-69.885"),
    "E_rad3": ("0.223",    "0.213",    "0.215"),
    "E_exch": ("-10.639",  "-9.950",   "0.000"),
    "E7":     ("-1302.348", "-1240.301", "-1257.046"),
}
Q1 = {"2^3S": F("16.592071"), "2^3P": F("15.819309")}
Q3 = {"2^3S": F("4.648724"), "2^3P": F("4.349766")}
Q52 = {"2^3S": F("8.125982"), "2^3P": F("7.514290")}
Z = 2
ALPHA_INV = 137.035999206          # PYP21 Table 6 caption
GAP = {"2^3S": -3.505}             # alpha^7 m, A1 (arithmetic on T-001); 2^3P about the same

def f(x, n=3):
    return f"{float(x):+.{n}f}"

print("1. Non-contact parts X_nc = X(He) - X(He+) * 2 Q1 / 32   [alpha^7 m]")
print(f"{'term':8s} {'2^3S':>10s} {'2^3P':>10s}")
tot = {"2^3S": F(0), "2^3P": F(0)}
rad = {"2^3S": F(0), "2^3P": F(0)}
for term in ("E_L", "E_SE", "E_VP", "E_rad2", "E_rad3", "E_exch"):
    row = []
    for i, st in enumerate(("2^3S", "2^3P")):
        ratio = 2 * Q1[st] / 32
        nc = F(T5[term][i]) - F(T5[term][2]) * ratio
        row.append(nc)
        tot[st] += nc
        if term != "E_exch":
            rad[st] += nc
    print(f"{term:8s} {f(row[0]):>10s} {f(row[1]):>10s}")
print(f"{'rad sum':8s} {f(rad['2^3S']):>10s} {f(rad['2^3P']):>10s}   (E_L + E_SE + E_VP + E_rad2 + E_rad3, non-contact)")
print(f"{'total':8s} {f(tot['2^3S']):>10s} {f(tot['2^3P']):>10s}   (all non-contact two-electron parts, incl. E_exch)")
print("   density ratios 2Q1/32:", f(2 * Q1['2^3S'] / 32, 7), f(2 * Q1['2^3P'] / 32, 7))
print("   check: contact part + non-contact total = He - He+ of Table 5:")
for i, st in enumerate(("2^3S", "2^3P")):
    ratio = 2 * Q1[st] / 32
    contact = F(T5["E7"][2]) * (ratio - 1)
    print(f"   {st}: contact {f(contact)} + non-contact {f(tot[st])} = {f(contact + tot[st])};"
          f" Table 5 He - He+ = {f(F(T5['E7'][i]) - F(T5['E7'][2]))}")

print()
print("2. The anomaly against these parts (2^3S gap = -3.505 alpha^7 m, A1):")
for st in ("2^3S", "2^3P"):
    print(f"   {st}: E_exch {f(F(T5['E_exch'][0 if st == '2^3S' else 1]))}, radiative non-contact {f(rad[st])},"
          f" net {f(tot[st])};  gap/net = {-3.505 / float(tot[st]):+.2f}")

print()
print("3. Scale of the logarithm in the three-body term of E_exch (PYP21 lines 244-256):")
print("   (1/pi)[ -(22/45) ln(alpha^-2/2) + (-772/675 + (22/45) ln 2) ] Z Q3 + (44/45)(1/pi) Z Q52")
L = math.log(ALPHA_INV**2 / 2)
for st in ("2^3S", "2^3P"):
    q3, q52 = float(Q3[st]), float(Q52[st])
    logpart = -(22 / 45) * L * Z * q3 / math.pi
    const = (-772 / 675 + (22 / 45) * math.log(2)) * Z * q3 / math.pi
    lnr = (44 / 45) * Z * q52 / math.pi
    unit = (44 / 45) * Z * q3 / math.pi      # alpha^7 m per unit of the bracket constant
    three = logpart + const + lnr
    # write the three-body term as unit * < ln(alpha r2) + gamma - 193/165 + ln 2 >_w
    mean_ln_r = q52 / q3 - 0.5772156649015329          # <ln r2>, weight delta(r1)/r2
    print(f"   {st}: log part {logpart:+.3f}, constant {const:+.3f}, ln r part {lnr:+.3f}, sum {three:+.3f} alpha^7 m")
    print(f"        = {unit:.4f} * [ln(2 alpha) + gamma - 193/165 + <ln r2>], <ln r2> = {mean_ln_r:.4f}"
          f" (r_eff = {math.exp(mean_ln_r):.3f} a.u.)")
    # what 'energy scale' K (a.u.) would the radiative non-contact part correspond to,
    # if it were unit * 2 * ln(K) with the same weight?  Descriptive only.
    k_eff = math.exp(float(rad[st]) / unit)
    print(f"        radiative non-contact part / unit = {float(rad[st]) / unit:+.3f};"
          f" net / unit = {float(tot[st]) / unit:+.3f}; gap / unit = {-3.505 / unit:+.3f}")
    x = (1 / ALPHA_INV) * math.exp(mean_ln_r)
    print(f"        alpha * r_eff = {x:.5f}; photon energy with k = 1/r_eff: {1 / x:.1f} a.u."
          f" = {1 / x / (Z * Z / 2):.1f} x the He+ 1s binding energy;"
          f" Coulomb parameter pi Z / sqrt(2 omega) there: {math.pi * Z / math.sqrt(2 / x):.2f}")
