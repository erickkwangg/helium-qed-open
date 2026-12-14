"""N2, step 1: the published alpha^7 m formulas split into the three groups of the all-order data, expanded in 1/Z.

Exploratory (DEVIATIONS.md D-007). Task N2 in helium/TASKS.md. Exact computer algebra (SymPy) for the bookkeeping;
the numbers use task H2's inputs, which are exact or ESTIMATES (as labelled there), so every group constant printed
here is an ESTIMATE with u from H2's stated input uncertainties, propagated linearly.

Groups (YPP22a = arXiv:2206.14161, the all-order data): SE = screened self-energy, VP = screened vacuum
polarization, N = two-photon exchange. The alpha^7 m correction at 1/Z^1 is m alpha^2 (Z alpha)^5 times
    c72 L^2 + c71 L + T,      L = ln[(Z alpha)^-2],
per group; T_g is the group's non-log constant (the Z -> 0 limit of the remainder y_g of RV1's
thomson_group_N.py / halfpower_by_group.py). T = T_SE + T_VP + T_N is YPP23's c1^(7,0) minus its two-loop part.

Assignment (task N2's "Do" line; physics judgments are labelled in the output):
  E_VP   (PYP21 lines 389-396, 402-403)            -> VP
  E_exch (PYP21 lines 245-258, 272-275), whole     -> N
  E_SE   (PYP21 lines 297-326, 332-334)            -> SE
  E_L    (the relativistic Bethe logarithm)        -> its one-electron terms to SE, its cross terms to N
  E_rad2 (two-loop, B50), E_rad3 (three-loop)      -> not in the all-order data (excluded from T)
The formulas are C0's transcriptions (helium/checks/c0/formulas.py; each checked against the LaTeX by a mechanical
second reading, 12 of 12). PYP21 writes logarithms as L = ln(alpha^-2/2) and La = ln(alpha^-2), and some operators
carry ln Z implicitly. YPP23 (arXiv:2211.17062v1, helike_ma7_4.tex, SHA-256 961cd108...70b4) lines 297-308 define
the ln Z-free operators:
  Q52 = Qt52 - lnZ Q3,  Q54 = Qt54 - lnZ Q10,  Q55 = Qt55 - (1/3) lnZ Q6T,  Q56 = Qt56 - lnZ Q1,
  Q57 = Qt57 + 2 Z lnZ Q1,  Q58 = Qt58 - lnZ Q18,  Q60 = Qt60 - lnZ Q6T,  Q63 = Qt63 - lnZ Q62
(their "1/2 ln Z^-2" is -lnZ). With L = Lz + 2 lnZ - ln 2 and La = Lz + 2 lnZ (Lz = ln[(Z alpha)^-2]) every PYP21
term becomes a function of Lz, lnZ and ln Z-free expectation values.

What this script does:
  1. Rewrites E_SE, E_VP, E_exch, E_rad2, E_rad3 in YPP23's variables and checks, as an identity in all symbols, that
        E72 Lz^2 + E71 Lz + E70  -  (E_SE + E_VP + E_exch + E_rad2 + E_rad3)  =  D
     where E72, E71, E70 are YPP23's eq:2-4 as transcribed and mechanically checked by H2 (e70_parts.py,
     c1_parts.py). D is then what E_L must be in PYP21's organisation. The script prints D: it must contain no Lz
     (E_L is a number without alpha dependence in PYP21) and is (Z^3/2pi) beta_L Q1 plus explicit ln Z terms.
  2. Shows which groups are ln Z-free on their own. An all-order group is a function of Z alpha alone at fixed 1/Z
     order, so its alpha expansion can contain ln Z only through ln(Z alpha). VP must be ln Z-free by itself; E_exch's
     ln Z terms must be cancelled by E_L's cross terms, and E_SE's by E_L's one-electron terms.
  3. Expands each group as X(Z) = Z^k (X_0 + X_1/Z) with H2's inputs and prints the Z^6 and Z^5 coefficients of the
     Lz^1 and Lz^0 parts: c71_g and T_g (VP), and E_exch's share of c71_N and T_N (ln Z dropped, which is exact
     for the sum E_exch + E_L,cross since that sum is ln Z-free).
  4. Prints T_N = T_N(E_exch) + (Q1_0/2pi) beta_L1,cross, and the value of beta_L1,cross each picture needs.

Run: python helium/derivation/n2/n2_groups.py   (about 1 minute)
"""

import pathlib
import sys

import sympy as sp
from sympy import Rational as R, log, pi

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
import formulas as fm  # noqa: E402  (C0's PYP21 transcriptions)
import c1_parts as cp  # noqa: E402  (YPP23 eq:2 and eq:3, H2 run 1)
import e70_parts as e70  # noqa: E402  (YPP23 eq:4 and E_sec, H2 run 5)
import c1_70_assembly as asm  # noqa: E402  (H2 run 6: inputs X_0, X_1 and their u)

Z = fm.Z
assert Z == e70.Z == cp.Z
lnZ, Lz = sp.symbols("lnZ Lz")
S = e70.S
C40_VALUE = sp.Float("0.417503770", 15)  # YPP23 line 310 (hydrogenic three-loop (Z alpha)^4 coefficient)

# ------------------------------------------------------------------ PYP21 -> YPP23 variables
SUBS = {
    fm.L: Lz + 2 * lnZ - log(2),           # L = ln(alpha^-2/2), alpha^-2 = (Z alpha)^-2 Z^2
    fm.La: Lz + 2 * lnZ,                   # La = ln(alpha^-2)
    fm.Q["Q52"]: S["Qt52"] - lnZ * S["Q3"],
    fm.Q["Q54"]: S["Qt54"] - lnZ * S["Q10"],
    fm.Q["Q55"]: S["Qt55"] - lnZ * S["Q6T"] / 3,
    fm.Q["Q57"]: S["Qt57"] + 2 * Z * lnZ * S["Q1"],
    fm.Q["Q58"]: S["Qt58"] - lnZ * S["Q18"],
    fm.Q["Q60"]: S["Qt60"] - lnZ * S["Q6T"],
    fm.Q["Q63"]: S["Qt63"] - lnZ * S["Q62"],
    # C0 reading A: S_EX = <H_exch^(5) G' H_R> with H_exch^(5) = -(7/(6 pi)) r^-3 (PYP21 line 234), so
    # S_EX = -(7/(6 pi)) S_R3 with YPP23's S_R3 = <r^-3 (E0 - H0)'^-1 H_R> (same resolvent).
    fm.S_EX: -R(7, 6) / pi * S["S_R3"],
    # The spin-dependent rows of PYP21 Tables 2-3 (S_SPIN) are YPP23's 2 <H_fs^(5) R H_fs^(4)> = 2 S_FS.
    fm.S_SPIN: 2 * S["S_FS"],
}


def to_ypp(expr):
    return sp.expand(sp.sympify(expr).subs(SUBS, simultaneous=True))


GROUPS = {
    "SE": to_ypp(fm.SE_FIRST + fm.SE_SEC),
    "VP": to_ypp(fm.VP_FIRST + fm.VP_SEC),
    "exch": to_ypp(fm.EXCH_FIRST + fm.EXCH_SEC),
    "rad2": to_ypp(fm.RAD2),
    "rad3": to_ypp(Z / (2 * pi**3) * S["Q1"] * S["C40"]),  # YPP23's C40 is PYP21's eq:QED3 bracket
}

YPP_TOTAL = sp.expand(cp.E72 * Lz**2 + cp.E71 * Lz + e70.E70.subs(S["Esec"], e70.ESEC))


def check_rad3_bracket():
    """PYP21's E_rad3 bracket (eq:QED3) equals YPP23's C40 = 0.417503770 to the printed digits."""
    v = sp.N(fm.RAD3_BRACKET.subs(fm.a4, sp.polylog(4, R(1, 2))), 20)
    return float(v)


def collect_lnz(expr):
    """{power of lnZ: coefficient} of a polynomial in lnZ."""
    p = sp.Poly(sp.expand(expr), lnZ)
    return {m[0]: sp.expand(c) for m, c in p.terms()}


def by_power(expr):
    """Group the monomials of expr by their leading power of Z (as e70_parts.terms_by_power), keeping Lz and lnZ."""
    out = {}
    for t in sp.Add.make_args(sp.expand(expr)):
        p = 0
        for f, e in t.as_powers_dict().items():
            if f == Z:
                p += e
            elif f in e70.DIM:
                p += e * e70.DIM[f]
        out.setdefault(p, []).append(t)
    return {p: sp.Add(*v) for p, v in out.items()}


def expand_1z(expr, x0, x1):
    """Z^6 and Z^5 coefficients of expr after X -> Z^k (X_0 + X_1/Z) (lnZ, Lz kept as symbols)."""
    sub = {s: Z ** e70.DIM[s] * (x0[s] + x1[s] / Z) for s in x0}
    e = sp.expand(sp.expand(expr).subs(sub, simultaneous=True))
    poly = sp.Poly(e, Z)
    assert poly.degree() <= 6, poly.degree()
    return sp.expand(e.coeff(Z, 6)), sp.expand(e.coeff(Z, 5))


def numeric(expr, sub, unc, x_unknown=()):
    """(value, u): expr with inputs inserted; u = sum |d expr/d X| u_X over estimated inputs (linear)."""
    zero = {f: 0 for f in x_unknown}
    val = sp.expand(expr.subs(sub).subs(zero))
    assert not val.free_symbols, val.free_symbols
    u = 0.0
    for s, us in unc.items():
        d = sp.diff(expr, s)
        if d == 0:
            continue
        u += abs(float(sp.expand(d.subs(sub).subs(zero)))) * us
    return float(val), u


def main():
    out = []
    w = out.append
    w("N2 step 1: the alpha^7 m formulas split by all-order group and expanded in 1/Z. Exploratory (D-007).")
    w("Bookkeeping exact (SymPy); numbers use H2's inputs and are ESTIMATES with u propagated linearly.")
    w("")
    # ---------------------------------------------------------------- 1. identity with YPP23
    pyp = sum(GROUPS.values())
    D = sp.expand(YPP_TOTAL - pyp)
    w("1. YPP23 eq:2-4 (Lz^2, Lz, non-log) minus PYP21's E_SE + E_VP + E_exch + E_rad2 + E_rad3, in YPP23 variables:")
    w(f"   C40 check: PYP21's E_rad3 bracket = {check_rad3_bracket():.9f} (YPP23 C40 = 0.417503770)")
    dl = sp.Poly(D, Lz)
    w(f"   powers of Lz in the difference D: {sorted(m[0] for m, _ in dl.terms())} (must be [0]: E_L has no alpha)")
    assert sorted(m[0] for m, _ in dl.terms()) == [0]
    beta_part = Z**3 / (2 * pi) * S["betaL"] * S["Q1"]
    rest = sp.expand(D - beta_part)
    w("   D - (Z^3/2pi) betaL Q1 = (what PYP21's numerical E_L contains besides YPP23's beta_L term):")
    for k, c in sorted(collect_lnz(rest).items()):
        w(f"     lnZ^{k}: {sp.simplify(c)}")
    w("")
    # ---------------------------------------------------------------- 2. ln Z by group
    w("2. Explicit lnZ terms of each group after the substitution (an all-order group must be lnZ-free):")
    lnz_parts = {}
    for g, ex in GROUPS.items():
        parts = collect_lnz(ex)
        lnz_parts[g] = {k: v for k, v in parts.items() if k > 0}
        if not lnz_parts[g]:
            w(f"   {g:5s}: none")
        for k, c in sorted(lnz_parts[g].items()):
            w(f"   {g:5s}: lnZ^{k} x [{sp.simplify(c)}]")
    w("   Reading: VP is lnZ-free by itself (as an all-order group must be). E_exch is not: its lnZ terms must be")
    w("   cancelled by the cross terms of E_L (the N group is E_exch + E_L,cross), and E_SE's by E_L's one-electron")
    w("   terms. The sum of all lnZ terms of D cancels the sum over groups (identity 1).")
    tot_lnz = sp.expand(sum(sum(v * lnZ**k for k, v in p.items()) for p in lnz_parts.values()))
    d_lnz = sp.expand(sum(v * lnZ**k for k, v in collect_lnz(rest).items() if k > 0))
    assert sp.expand(tot_lnz + d_lnz) == 0
    w("   check: lnZ terms of D = - (sum of the groups' lnZ terms): True")
    w("")
    # ---------------------------------------------------------------- 3. 1/Z expansion with H2's inputs
    x0 = {s: sp.Symbol(f"{s}_0") for s in e70.SYMS if s not in (S["B50"], S["C40"])}
    x1 = {s: sp.Symbol(f"{s}_1") for s in e70.SYMS if s not in (S["B50"], S["C40"])}
    unknown = [x0[S["betaL"]], x1[S["betaL"]], x0[S["S_FS"]], x1[S["S_FS"]]]
    results = {}
    for st, label in (("S", "2^3S"), ("P", "2^3P centroid")):
        vals0, vals1, unc = asm.values(st, x0, x1)
        sub = {**vals0, **vals1, S["B50"]: asm.B50_VALUE, S["C40"]: C40_VALUE}
        sub = {k: v for k, v in sub.items() if k not in unknown}
        w(f"3. {label}: Z^6 and Z^5 coefficients per group (lnZ -> 0 after the substitution; Lz kept)")
        res = {}
        for g, ex in GROUPS.items():
            ex0 = sp.expand(ex.subs(lnZ, 0))
            c6, c5 = expand_1z(ex0, x0, x1)
            row = {}
            for name, c in (("Z6", c6), ("Z5", c5)):
                pl = sp.Poly(c, Lz)
                for (k,), cc in pl.terms():
                    v, u = numeric(cc, sub, unc, unknown)
                    row[(name, k)] = (v, u)
            res[g] = row
            items = "; ".join(f"{n} Lz^{k}: {v:+.9f} (u {u:.1e})" for (n, k), (v, u) in sorted(row.items()))
            w(f"   {g:5s} {items}")
        # beta_L term (E_L's YPP23 part), as a function of beta_L0, beta_L1
        bl6, bl5 = expand_1z(beta_part, x0, x1)
        c_b0 = float(sp.expand(bl5.diff(x0[S["betaL"]]).subs(sub)))
        c_b1 = float(sp.expand(bl5.diff(x1[S["betaL"]]).subs(sub)))
        w(f"   beta_L term at Z^5: ({c_b0:+.9f}) beta_L0 + ({c_b1:+.9f}) beta_L1")
        s71 = sum(res[g].get(("Z5", 1), (0.0, 0.0))[0] for g in res)
        ref71 = asm.run4_c1_71()[st]
        w(f"   check: sum of the groups' Z^5 Lz coefficients = {s71:+.6f}; H2 run 4's c1^(7,1) = {ref71:+.6f}"
          " (E_L has no Lz, so they must agree)")
        assert abs(s71 - ref71) < 2e-6
        results[st] = (res, c_b0, c_b1)
        w("")
    # ---------------------------------------------------------------- 4. the N2 comparison (2^3S)
    res, c_b0, c_b1 = results["S"]
    t_vp, u_vp = res["VP"][("Z5", 0)]
    c71_vp = res["VP"][("Z5", 1)][0]
    t_ex, u_ex = res["exch"][("Z5", 0)]
    c71_ex = res["exch"][("Z5", 1)][0]
    t_se_f, u_se_f = res["SE"][("Z5", 0)]
    t_2l = res["rad2"][("Z5", 0)][0]
    w("4. 2^3S: the group constants")
    w(f"   VP: c71_VP = {c71_vp:+.6f} (H1 / RV1 use +0.00898);  T_VP = {t_vp:+.6f} (u {u_vp:.1e})")
    w("       all-order VP remainder (RV1 halfpower_by_group_output.txt): +0.0518 at Z = 10, +0.0483 at Z = 40;")
    w("       polynomial intercepts 0.054-0.055 (RV1 FINDINGS 3.5).")
    w(f"   N, E_exch part: c71 = {c71_ex:+.7f} (RV1's assumed c71_N = -0.0708894, from H2 run 1);")
    w(f"       T_N(E_exch) = {t_ex:+.6f} (u {u_ex:.1e})")
    w("   N = E_exch + E_L,cross. E_L,cross has no Z^6 term (E_exch starts at Z^5; the N group is order alpha^2),")
    w("   so beta_L0,cross = 0 and T_N = T_N(E_exch) + (Q1_0/2pi) beta_L1,cross with Q1_0/2pi =" f" {c_b1:.9f}.")
    t_pub = 0.3211 - t_2l
    w(f"   Published total T = c1^(7,0) - c1(2loop) = 0.3211(4) - ({t_2l:.6f}) = {t_pub:.4f}")
    w(f"   SE formula part T_SE(E_SE) = {t_se_f:+.6f} (u {u_se_f:.1e})")
    w(f"   => T_L (all of E_L at Z^5, implied by the published total) = T - T_VP - T_N(E_exch) - T_SE(E_SE)"
      f" = {t_pub - t_vp - t_ex - t_se_f:+.5f}")
    for lo, hi, what in ((0.50, 0.54, "RV1 model + all-order data"), (0.31, 0.33, "polynomial extrapolation")):
        b_lo, b_hi = (lo - t_ex) / c_b1, (hi - t_ex) / c_b1
        w(f"   T_N in [{lo}, {hi}] ({what}) needs beta_L1,cross in [{b_lo:+.4f}, {b_hi:+.4f}],"
          f" i.e. T_L,cross = (Q1_0/2pi) beta_L1,cross in [{lo - t_ex:+.4f}, {hi - t_ex:+.4f}];"
          f" then T_SE = T - T_VP - T_N in [{t_pub - t_vp - hi:.4f}, {t_pub - t_vp - lo:.4f}]")
    w("   (all-order SE group, RV1 halfpower_by_group_output.txt: polynomial intercepts 2.165 (quadratic), 2.200 (cubic),")
    w("    with all of c1^(8,1) subtracted in SE; n2_vp_data_output.txt gives them with the VP share moved out)")
    w("")
    w("5. Context numbers for NOTES.md section 3 (not results):")
    q3_0 = sp.Rational(49, 108)  # Q3 at leading order, 2^3S (H2 run 1, exact)
    lnk0_1s = sp.Float("2.984128555765498", 16)  # hydrogen 1S Bethe log ln(k0/Ry) (RV1 thomson_model.py, C6)
    fc = float(8 / (9 * pi) * q3_0 * (lnk0_1s - log(2)))
    w(f"   RV1's frozen-core E_L2 seagull partner (P-037), lnZ dropped: (8/(9 pi)) Q3_0 (ln k0(1S) - ln 2) = {fc:.4f}")
    delta0 = sp.Rational(9, 8)  # YPP23/H1 normalization: delta = pi <delta(r1) + delta(r2)>, 1 for hydrogen 1s
    sens = float(sp.Rational(4, 3) / pi * delta0)
    w(f"   alpha^5 test: moving a cross part l1x of l1 from SE to N shifts a50(N) by (4/(3 pi)) delta_0 l1x ="
      f" {sens:.5f} l1x; H1's 2^3S D5(N) U = 0.002 is reached at l1x = {0.002 / sens:.4f}")
    print("\n".join(out))
    return results


if __name__ == "__main__":
    main()
