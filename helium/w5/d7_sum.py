#!/usr/bin/env python3
"""W5 stage D7 part 3: E_SE's alpha^7 m sum from our own pieces, the cancellation of 1/eps, and d -> 3.

E_SE = E_sec,SE + E_L^Lambda + E_M + E_H (PYP21r, arXiv:2012.00503v2, section sec:SE). Every piece is read
from our own committed outputs; nothing printed in the paper is used, except two inputs kept as symbols:
  - chi, the one-loop constant of delta H_3 = (e^2/m^3) E^2 chi (an external input, Jentschura et al. 2005):
    chi = (alpha/pi)(chi0 + chi_m1/eps). Its O(eps) part multiplies no pole that survives (see below).
  - h2, E_2's coefficient, H_2 = pi alpha^3 h2 q. E_2 is finite (a tree-level seagull with two magnetic
    vertices, one of them kappa; its bubble integral converges at d = 3). Its value is not used here: the
    comparison of E_2 with the paper waits for the owner (NOTES 21g).

Pieces (all exact; Laurent expansions are taken coefficient by coefficient, never of a large sum):
  E_sec,SE : the first-order leftover of the second-order rewriting (d3_x3.json, per electron, atomic units)
             times its coefficient c_sec = 5/9 + (2/3) ln(alpha^-2) - (2/3) ln(2 lambda) (d3_second_order.json),
             written here as 5/9 + (1/3)(lnLambda_eps - 1/eps); with S_HR and X_1 under the same coefficient.
  E_L      : H_L^Lambda (d4_l3.json, "H_L"), as (finite, lnLambda_eps) pairs.
  E_M      : H_M (d5_middle_energy.json), with H_M1's constant exact (d5_m1_exact.json).
  E_H      : H_9, H_10, H_11 (d6_e9_e11.json), H_14 (d6_e14.json), H_1, H_4, H_7 + H_8, H_15, H_16
             (d6_e1_e16.json; H_3 = (1/24) alpha^2 s1s2 sum_a {p_a^2, delta(r)} vanishes on triplets and is
             left out), H_5 + H_6 and H_12's kappa part (d6_e5_e6.json), H_13 = chi (grad V)^2 + (1<->2) with
             (grad_1 V)^2 = N_1.N_1 - 2 N_1.F + F.F and F.F -> -pi^2 alpha^2 g(eps) q^(1 - 2 eps) (d6_e5_e6.json),
             and H_2 (symbol).
  identity : alpha [(P1 - P2).q]^2/q^2 = (1/(4 pi)){N_1.F + (1<->2)} + (pi alpha^2/2) g(eps) q^(1 - 2 eps)
             (d4_l2c.json), applied to the Y = [(P1 - P2).q]^2/q^2 terms of the sum.

What "1/eps cancels" means here, as in PYP21r: in every operator except the pure electron-nucleus
delta^d(r_a) terms with state-independent coefficients. Those (including the delta part hidden in the
d-dimensional [(Z alpha)^2/r1^4]_eps, D3 part 2a) are dropped and restored by matching to the hydrogenic 1S
result (the coefficient delta; D7's next part). With the pole coefficient of every other block zero, each
block's operator can be taken at d = 3, and its O(eps) parts drop out.

Output: E_SE^A (coordinate space) and E_SE^B (electron-electron kernels in momentum space), in atomic units
with alpha^7 pulled out, each coefficient split into its finite part, its L part (L = 2 ln(alpha^-2) - 2 ln 2,
PYP21r's script L) and its ln(lambda) part; lnLambda_eps = 1/eps + L - 2 ln(lambda). The ln(lambda) terms
are kept (their cancellation against E_exch and the Bethe-logarithm part is C1's row 8, not done here).

  python helium/w5/d7_sum.py > helium/w5/d7_sum_output.txt     (writes d7_sum.json; a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
EPS = sp.Symbol("epsilon")
LNL = sp.Symbol("lnLambda_eps")
L = sp.Symbol("L")
LNLAM = sp.Symbol("lnlambda")
LNQ = sp.Symbol("lnq")
LNALPHA = sp.Symbol("lnalpha")
CHI0, CHIM = sp.symbols("chi0 chi_m1")
H2 = sp.Symbol("h2")
R = sp.Rational
LOC = {"epsilon": EPS, "lnq": LNQ, "lnLambda_eps": LNL}

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)})
    print(f"  [{'pass' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))


def load(name):
    return json.loads((HERE / name).read_text())


def S(x):
    return sp.sympify(x, locals=LOC)


def laurent(c, order=0):
    """Laurent series of one scalar coefficient through eps^order (rational functions of eps only)."""
    c = sp.cancel(S(c))
    return sp.expand(sp.series(c, EPS, 0, order + 1).removeO())


def trunc(x):
    """Drop powers of eps above 0 from an expanded Laurent polynomial."""
    x = sp.expand(x)
    return sp.expand(sum(x.coeff(EPS, n) * EPS ** n for n in range(-2, 1)))


G_QFACTOR = 1 + 2 * sp.log(2) * EPS - 2 * EPS * LNQ      # g(eps) q^(-2 eps) through O(eps), g = 1 + 2 ln 2 eps


def lnl_pair(finite, lnl):
    """finite + lnl * lnLambda_eps, as a Laurent polynomial in eps with L and ln(lambda)."""
    return sp.expand(S(finite) + S(lnl) * (1 / EPS + L - 2 * LNLAM))


class Blocks:
    """Coefficients per operator block, with the contributing sources."""

    def __init__(self):
        self.c = {}
        self.src = {}

    def add(self, block, value, source):
        self.c[block] = sp.expand(self.c.get(block, 0) + value)
        self.src.setdefault(block, []).append(source)


def main():
    print("W5 stage D7 part 3: E_SE = E_sec,SE + E_L + E_M + E_H from our own pieces; 1/eps; d -> 3")
    A = Blocks()   # (1/pi) x operator, atomic units, per electron with (1<->2) implied unless marked "total"
    B = Blocks()   # alpha^7 x momentum-space kernel (atomic units); "piq ..." blocks are pi x kernel q
    chi = CHI0 + CHIM / EPS                                   # chi in alpha/pi units

    # ---- E_sec,SE: the leftover, S_HR and X_1 under c_sec = 5/9 + (1/3)(lnLambda_eps - 1/eps) ----
    so = load("d3_second_order.json")["D_coefficients"]
    c_sec = sp.expand(R(5, 9) + R(1, 3) * (L - 2 * LNLAM))
    al, lam = sp.symbols("alpha lambda", positive=True)
    printed_form = R(5, 9) + R(2, 3) * sp.log(al ** -2) - R(2, 3) * sp.log(2 * lam)
    ours_form = c_sec.subs({L: 2 * sp.log(al ** -2) - 2 * sp.log(2), LNLAM: sp.log(lam)})
    check("c_sec = 5/9 + (L - 2 ln lambda)/3 equals d3_second_order.json's S_HR coefficient",
          sp.simplify(sp.expand_log(printed_form - ours_form, force=True)) == 0
          and so["SHR_coefficient_SE_times_pi_lambda"] == "5/9 + (2/3)*ln(alpha^-2) - (2/3)*ln(2*lambda)")
    x3 = load("d3_x3.json")
    lo = x3["leftover_d_dim"]
    ev = sp.Symbol("Ev_inv_r")
    e0 = sp.Symbol("E0")
    names = {"[Z^2/r1^4]_eps": "Z^2/r1^4", "u1^2 Z/r1": "u1^2 Z/r1", "u1 Z^2/r1^2": "u1 Z^2/r1^2", "Y1": "Y1",
             "p1^2 (Z/r1) p2^2": "p1^2 (Z/r1) p2^2", "p1^i (Z/r1) X^ij p2^j": "p1^i (Z/r1) X^ij p2^j",
             "pi Z delta(r1)/r2": "pi Z delta(r1)/r2"}
    for key, val in lo.items():
        if key == "pi Z delta(r1)":
            v = sp.expand(sp.sympify(val, locals={"E0": e0, "Ev_inv_r": ev}))
            A.add("pi Z delta(r1) E0", c_sec * v.coeff(e0), "E_sec leftover")
            A.add("pi Z delta(r1) <1/r>", c_sec * v.coeff(ev), "E_sec leftover")
            assert sp.expand(v - v.coeff(e0) * e0 - v.coeff(ev) * ev) == 0
        else:
            A.add(names[key], c_sec * S(val), "E_sec leftover")
    A.add("S_HR = <H_R' G' H_R> (total)", c_sec, "E_sec")
    x1 = sp.expand(sp.sympify(x3["X1"], locals={"E0": e0, "Ev_inv_r": ev, "E4": sp.Symbol("E4")}))
    check("X_1 = E4 (2<1/r> - 4 E0) (d3_x3.json)", sp.expand(x1 - sp.Symbol("E4") * (2 * ev - 4 * e0)) == 0)
    A.add("E4 (2<1/r> - 4 E0) (total)", c_sec, "E_sec X_1")

    # ---- E_L^Lambda: H_L (finite, lnLambda_eps) ----
    hl = load("d4_l3.json")["H_L"]
    for k, v in hl["en"].items():
        val = lnl_pair(v["finite"], v["lnLambda_eps"])
        if k == "dEV":
            A.add("dEV", val, "E_L")
        else:
            A.add({"NN": "Z^2/r1^4", "NF": "N1.F", "pdp": "p1 pi Z delta(r1) p1"}[k], val, "E_L")
    for k, v in hl["ee"].items():
        val = lnl_pair(v["finite"], v["lnLambda_eps"])
        B.add({"(P1-P2)^2": "(P1-P2)^2", "q^2": "q^2", "P1.P2": "P1.P2", "(P1.q)(P2.q)/q^2": "(P1.q)(P2.q)/q^2",
               "Y": "Y", "s1s2 q^2": "s1s2 q^2"}[k], val, "E_L")
    v = hl["pi alpha^3 q"]
    B.add("piq", lnl_pair(v["finite"], v["lnLambda_eps"]), "E_L")

    # ---- E_M: H_M, with H_M1's constant exact ----
    m = load("d5_middle_energy.json")
    hm = m["H_M"]
    h1 = S(load("d5_m1_exact.json")["h1_exact"])
    check("H_M's constant = H_M1 (exact, d5_m1_exact.json) + H_M2's 4/9",
          sp.simplify(S(hm["finite"]) - h1 - S(m["H_M2"]["h_finite"])) == 0)
    B.add("piq", sp.expand(h1 + S(m["H_M2"]["h_finite"]) + S(hm["pole"]) / EPS + S(hm["lnq"]) * LNQ), "E_M")

    # ---- E_H ----
    d69 = load("d6_e9_e11.json")
    for k, blk in (("q^2", "q^2"), ("P1.P2", "P1.P2"), ("sigma1.sigma2 q^2", "s1s2 q^2")):
        B.add(blk, laurent(d69["H9_exact"][k]), "H_9")
    c10 = laurent(d69["H10"]["coefficient_exact"])
    c11 = laurent(d69["H11"]["coefficient_exact"])
    assert d69["H10"]["operator"].startswith("-2 (E0 - V - p2^2/2) Z delta^d(r_1) + p1 Z delta^d(r_1) p1")
    # alpha^2 Z delta = (alpha/pi) pi Z alpha delta: the same coefficients in the (alpha/pi) dEV, pdp basis
    A.add("p1 pi Z delta(r1) p1", c10, "H_10")
    A.add("dEV", -2 * c10, "H_10")
    A.add("dEV", c11, "H_11")
    inv_names = {"q.q": "s", "P1.P2": "c", "P2.P1": "c", "P1.P1": "a", "P2.P2": "b", "q.P1": "t1", "P1.q": "t1",
                 "q.P2": "t2", "P2.q": "t2"}
    a, b, c, s, t1, t2 = sp.symbols("a b c s t1 t2")
    symtab = {"a": a, "b": b, "c": c, "s": s, "t1": t1, "t2": t2}

    def inv(key):
        out = 1
        for fac in key.strip("()").split(")("):
            out *= symtab[inv_names[fac]]
        return out

    kern = {"si": 0, "ss": 0}
    h14 = load("d6_e14.json")["H14_over_q2"]
    for part, tab in h14.items():
        for key, val in tab.items():
            kern["si" if part == "spin_independent" else "ss"] += laurent(val) * inv(key) / s
    rows = load("d6_e1_e16.json")["H_alpha2"]
    for name in ("E1", "E4", "E7+E8", "E15", "E16"):
        for key, val in rows[name].items():
            part, rest = key.split(": ")
            iv, qp = rest.split(" / (q.q)^")
            kern["si" if part == "spin_independent" else "ss"] += laurent(val["exact"]) * inv(iv) / s ** int(qp)
    D2, Y, T12 = sp.symbols("D2 Y T12")
    for part, pre in (("si", ""), ("ss", "s1s2 ")):
        k = sp.expand(kern[part] * s)          # polynomial in a, b, c, s, t1, t2 of degree 2 in s's units
        # a + b = (P1 - P2)^2 + 2 P1.P2 and t1^2 + t2^2 = s Y + 2 t1 t2, by symmetric pairs (checked)
        poly = sp.Poly(k, a, b, c, s, t1, t2)
        coeffs = {mon: co for mon, co in zip(poly.monoms(), poly.coeffs())}
        get = lambda mon: coeffs.pop(mon, 0)  # noqa: E731
        ca, cb = get((1, 0, 0, 1, 0, 0)), get((0, 1, 0, 1, 0, 0))
        cs = get((0, 0, 0, 2, 0, 0))
        cc = get((0, 0, 1, 1, 0, 0))
        c11_, c22_ = get((0, 0, 0, 0, 2, 0)), get((0, 0, 0, 0, 0, 2))
        c12_ = get((0, 0, 0, 0, 1, 1))
        check(f"E_H rows' {part} kernel is symmetric in the electrons and in the paper's invariants",
              sp.expand(ca - cb) == 0 and sp.expand(c11_ - c22_) == 0 and not coeffs, coeffs)
        for blk, val in ((pre + "(P1-P2)^2", ca), (pre + "q^2", cs), (pre + "P1.P2", cc + 2 * ca),
                         (pre + "Y", c11_), (pre + "(P1.q)(P2.q)/q^2", c12_ + 2 * c11_)):
            if sp.expand(val) != 0:
                B.add(blk, sp.expand(val), "H_1, H_4, H_7+H_8, H_14, H_15, H_16")
    h56 = load("d6_e5_e6.json")
    assert h56["nabla1V_squared"] == "(grad_1 V)^2 = N_1.N_1 - 2 N_1.F + F.F"
    hh = h56["H"]
    A.add("s1s2 N1.F", laurent(hh["H5+H6"]["sigma1.sigma2 (alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["exact"]),
          "H_5+H_6")
    B.add("s1s2 piq", trunc(laurent(hh["H5+H6"]["sigma1.sigma2 pi alpha^3 g(eps) q^(1-2eps)"]["exact"]) * G_QFACTOR), "H_5+H_6")
    h12 = hh["H12 (kappa part)"]
    A.add("Z^2/r1^4", laurent(h12["(alpha/pi) {[(Z alpha)^2/r1^4]_eps + (1<->2)}"]["exact"]), "H_12")
    A.add("N1.F", laurent(h12["(alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["exact"]), "H_12")
    B.add("piq", trunc(laurent(h12["pi alpha^3 g(eps) q^(1-2eps)"]["exact"]) * G_QFACTOR), "H_12")
    # H_13 = chi {(grad_1 V)^2 + (1<->2)}: N.N with chi, N.F with -2 chi, and 2 chi F.F = -2 chi pi^2 alpha^2 g q^(1-2eps)
    # in (alpha/pi) units, i.e. pi alpha^3 (-2 chi) g q^(1-2eps)
    A.add("Z^2/r1^4", chi, "H_13 (chi)")
    A.add("N1.F", -2 * chi, "H_13 (chi)")
    B.add("piq", trunc(sp.expand(-2 * chi * G_QFACTOR)), "H_13 (chi)")
    B.add("piq", H2, "H_2 (symbol h2)")

    # ---- the identity for the Y terms ----
    idt = load("d4_l2c.json")["identity_2ph"]
    check("identity 2ph:to:3ph as stored: NF 1/(4 pi), q pi/2 with g q^(-2 eps)",
          S(idt["NF_coefficient"]) == 1 / (4 * sp.pi) and S(idt["q_coefficient_alpha2"]) == sp.pi / 2
          and sp.expand(S(idt["q_factor_through_eps1"]) - G_QFACTOR) == 0)
    for pre, ablk in (("", "N1.F"), ("s1s2 ", "s1s2 N1.F")):
        cy = B.c.pop(pre + "Y", 0)
        srcs = B.src.pop(pre + "Y", [])
        if cy == 0:
            continue
        # alpha^2 cy Y = cy alpha [alpha Y] = (alpha/pi)(cy/4){N1.F + (1<->2)} + pi alpha^3 (cy/2) g q^(1-2 eps)
        A.add(ablk, sp.expand(cy / 4), "identity on Y (" + ", ".join(srcs) + ")")
        B.add(pre + "piq", trunc(sp.expand(cy / 2 * G_QFACTOR)), "identity on Y (" + ", ".join(srcs) + ")")

    # ---- the dEV block in the paper's d = 3 operators: pi Z delta(r1)(E0 + Z/r2 - 1/r2 - p2^2/2) ----
    # (V = -Z/r1 - Z/r2 + 1/r; delta^d(r1)[1/r1]_eps = 0 and delta(r1)/r = delta(r1)/r2)
    dev = A.c.pop("dEV")
    dsrc = A.src.pop("dEV")
    A.add("pi Z delta(r1) E0", dev, "dEV: " + ", ".join(dsrc))
    A.add("pi Z delta(r1)/r2", -dev, "dEV: " + ", ".join(dsrc))
    A.add("pi Z delta(r1) Z/r2", dev, "dEV: " + ", ".join(dsrc))
    A.add("pi Z delta(r1) p2^2", -dev / 2, "dEV: " + ", ".join(dsrc))

    # ---- the poles ----
    print("poles (coefficient of 1/eps) per block, chi = (alpha/pi)(chi0 + chi_m1/eps):")
    pole_rows = {}
    chi_solutions = {}
    for tag, blocks in (("A", A), ("B", B)):
        for blk, val in blocks.c.items():
            p = sp.expand(sp.expand(val).coeff(EPS, -1))
            pole_rows[f"{tag}: {blk}"] = str(p)
            if p.has(CHIM):
                sol = sp.solve(p, CHIM)
                chi_solutions[f"{tag}: {blk}"] = [str(x) for x in sol]
            print(f"    {tag}: {blk}: {p}")
            check(f"no 1/eps^2 in {tag}: {blk}", sp.expand(val).coeff(EPS, -2) == 0)
    check("each block with chi in its pole fixes chi_m1 = -1/3",
          len(chi_solutions) == 3 and all(v == ["-1/3"] for v in chi_solutions.values()), chi_solutions)
    chim = R(-1, 3)
    nonzero = {k: v for k, v in pole_rows.items() if sp.expand(S(v).subs(CHIM, chim)) != 0}
    check("with chi_m1 = -1/3 every pole cancels (all blocks, both parts)", not nonzero, nonzero)

    # ---- d -> 3: finite parts, split into constant, L and ln(lambda) ----
    def split(val):
        f = sp.expand(sp.expand(val).subs(CHIM, chim).coeff(EPS, 0))
        lpart = sp.expand(f.coeff(L))
        lam_part = sp.expand(f.coeff(LNLAM))
        rest = sp.expand(f - lpart * L - lam_part * LNLAM)
        return {"constant": str(rest), "L": str(lpart), "lnlambda": str(lam_part)}

    out_A = {blk: split(val) for blk, val in A.c.items()}
    out_B = {}
    for blk, val in B.c.items():
        sp_ = split(val)
        if blk.endswith("piq"):
            con = S(sp_["constant"])
            lq = sp.expand(con.coeff(LNQ))
            # atomic units: ln q (natural) = ln q (atomic) + ln alpha
            sp_ = {"constant": str(sp.expand(con - lq * LNQ)), "lnq": str(lq), "lnalpha": str(lq),
                   "L": sp_["L"], "lnlambda": sp_["lnlambda"]}
        out_B[blk] = sp_
    for k, v in list(out_A.items()) + list(out_B.items()):
        check(f"ln(lambda) enters only through lnLambda_eps: {k}",
              sp.expand(S(v["lnlambda"]) + 2 * S(v["L"])) == 0)
    check("the identity removed every Y term", "Y" not in B.c and "s1s2 Y" not in B.c)
    # an observation, not a check (no rule requires it): the ln 2 of E_L, E_M and H_13 in the q block's constant
    q_ln2 = sp.expand(S(out_B["piq"]["constant"])).coeff(sp.log(2))
    print(f"  observation: coefficient of ln 2 in the q block's constant: {q_ln2}")

    print("E_SE^A, (1/pi) x operator (atomic units, alpha^7 pulled out; + (1<->2) unless 'total'); delta not included:")
    for blk, v in out_A.items():
        print(f"    {blk}: {v['constant']} + L ({v['L']}) + ln(lambda) ({v['lnlambda']})   [{', '.join(A.src[blk])}]")
    print("E_SE^B, momentum-space kernels (atomic units, alpha^7 pulled out; 'piq' = pi x q):")
    for blk, v in out_B.items():
        extra = f" + lnq ({v['lnq']}) + ln(alpha) ({v['lnalpha']})" if "lnq" in v else ""
        print(f"    {blk}: {v['constant']}{extra} + L ({v['L']}) + ln(lambda) ({v['lnlambda']})   [{', '.join(B.src[blk])}]")
    ok = all(c_["pass"] for c_ in CHECKS)
    print(f"{sum(c_['pass'] for c_ in CHECKS)} of {len(CHECKS)} checks pass")
    res = {
        "stage": "W5 D7 part 3: E_SE's first-order sum from our own pieces, the 1/eps cancellation, d -> 3",
        "units": "E_SE^A: (1/pi) x operator, atomic units, alpha^7 m pulled out, per electron with (1<->2) unless "
                 "'(total)'; N1.F = Z r1.r/(r1^3 r^3); dEV rewritten as pi Z delta(r1)(E0 + Z/r2 - 1/r2 - p2^2/2); "
                 "u1 = E0 + Z/r2 - 1/r, Y1 = (E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2 - (1/2) p1 (Z^2/r1^2) p1, "
                 "X^ij = (delta^ij + r^i r^j/r^2)/r. E_SE^B: alpha^7 m x momentum-space kernels in atomic units "
                 "(q = p1' - p1, P_a = (p_a + p_a')/2), 'piq' = pi |q|; s1s2 = sigma1^ij sigma2^ij (= 2 on triplets "
                 "at d = 3). L = 2 ln(alpha^-2) - 2 ln 2; lnLambda_eps = 1/eps + L - 2 ln(lambda).",
        "symbols": {"chi0": "finite part of chi in alpha/pi units (external input, not used)",
                    "chi_m1": "pole part of chi; fixed here by the cancellation", "h2": "H_2 = pi alpha^3 h2 q (not used)",
                    "E0": "nonrelativistic energy", "E4": "E^(4)", "<1/r>": "expectation value"},
        "not_included": ["the coefficient delta of the pure electron-nucleus delta(r_a) terms (matching, next part)",
                         "the spin-dependent second-order term 2<H''(5) G' H''(4)> (D9, SO1, PS1, PS2)",
                         "H_3 (vanishes on triplets)"],
        "poles_by_block_before_chi": pole_rows,
        "chi_m1_from_each_block": chi_solutions,
        "chi_m1_required": str(chim),
        "observation_q_block_ln2_coefficient": str(q_ln2),
        "E_SE_A": out_A,
        "E_SE_B": out_B,
        "sources_by_block": {"A": A.src, "B": B.src},
        "checks": CHECKS,
        "all_checks_pass": ok,
    }
    (HERE / "d7_sum.json").write_text(json.dumps(res, indent=1) + "\n")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
