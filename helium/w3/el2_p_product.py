#!/usr/bin/env python3
"""W3b item 3 (run 6, 2026-12-29; EXPLORATORY under D-007): RV1's limit test of proposal N4 as a run of W3's own
code on a product state. Every number from this file is an **estimate** unless it says exact. Nothing here
changes E_L2, E_L or a verdict of W3, and nothing is compared with a published number (none exists).

    python helium/w3/el2_p_product.py direct --n 2 3 4 5 6 --out helium/w3/el2_p_product_direct.json
    python helium/w3/el2_p_product.py build --n 3 --omega 4 --out helium/w3/el2_p_product_rows/n3_O4.json
    python helium/w3/el2_p_product.py read --out helium/w3/el2_p_product.json --text helium/w3/el2_p_product.txt

THE TEST (reviews/RV1/REPORT.md section 6, N4; NOTES.md 37d, 38e, 39f). For a 1s core and a distant outer
electron the two-electron (K) part of E_L2 must tend to (8 Z/(9 pi)) Q_3 ln(Z^2 k_0/2), k_0 the hydrogen 1s
Bethe-logarithm energy in Rydberg. In two factors (el2_p_split.py): E_L2,K = -(4/3 pi) D_K2 L, with the
strength D_K2 = sum t omega and the mean logarithm L = sum t omega ln|omega| / sum t omega. The strength half
is settled exactly (38e: D_K2 = -(2Z/3) Q_3 - (Z/2) Q_62). What is tested here is the other half:
    L  ->  T = ln(Z^2 k_0/2) = ln 2 + ln k_0 = 3.677 276      (Z = 2; our own ln k_0, el2_split.own_lnk0).
A slip of ln 2 in the K part's photon cutoff (RV1 section 5, item 2) would move L by 0.693.

THE STATE (exact). psi_m = r1_m F(r1) exp(-Z r2) - (1 <-> 2), F(r) exp(Z r/n) a polynomial of degree n - 2:
the antisymmetrized product of a hydrogen-like 1s and np orbital, both at the full charge Z = 2, NO repulsion.
It is an exact eigenvector of H_0 = T - Z V (W dropped) in pstate.pstate_set(n - 2, Z/n, Z), with
E = -(Z^2/2)(1 + 1/n^2). `product_state` gets it by inverse iteration at a shift 1/1000 below that energy; the
test file checks the energy, the coefficients against the confluent series (2 - n)_k/((4)_k k!) (2Z/n)^k,
<T> = -E, Q_1 = 16 and Q_3 = 32/n^2 (the outer p electron has no density at the nucleus: NOTES 39f).

THE RUN OF THE CODE. `build` IS el2_p_split.build (which is el2_p_pl2.build with the K part of the source
projected as well), with three things swapped in while it runs and restored afterwards:
  states.solve_state      -> the product state above;
  pfam.exact_components   -> the same exact matrices with W replaced by W - W, so that H = T - Z V;
  el2_p_pl2.families      -> `product_families`: el2_p_pl2.families with the outer exponent 3/5 of the real
                             2^3P replaced by Z/n wherever it stands (the bulk pair and the steep sets'
                             spectator), nothing else changed.
The source D psi (with the true K of the two electrons), the quadrature, the exact dipole vector, the spectrum
and checks 1 to 3 are W3's, untouched. The sum rules hold without W as they stand: [H_0, d_1 + d_2] has no
electron-electron term either way, so sum t omega = D_K2 = (Z/2) sum_m <(K d psi_m).(r_1/r_1^3 + r_2/r_2^3) psi_m>
and -sum t = A_K (el2_p_split.direct_row on the product state).

HOW THE LIMIT IS APPROACHED (a judgment; its strength half is tested on the state alone, `direct`). NOTES 39f
chose a p electron because it has no density at the nucleus. Its density NEAR the nucleus still falls only like
(n^2 - 1)/n^5 while Q_3 falls like 1/n^2, so every correction to the frozen core is of relative order 1/n. The
state gives the size exactly: x(n) = 1 - D_fc/D_K2, D_fc = -(2Z/3) Q_3 = -128/(3 n^2), is the share of the true
strength that the frozen core does not have. If that share has a mean logarithm L_o of its own and the frozen
core's share has T, then L(n) = T + x(n) (L_o - T). L_o can depend on n at relative order 1/n^2 (the outer
orbital near the core changes shape at that order). Hence the law
    L(n) = L_inf + c x(n) [1 + e/n^2],        three unknowns, linear in (L_inf, c, c e).
`direct` prints x(n) and x(n) n^3/(n^2 - 1) for n = 2 to 6 BEFORE the rule below is fixed: both are numbers of
the state alone (no response row).

RULE PS, FIXED HERE BEFORE ANY ROW OF THIS FILE EXISTS (exploratory; not blind in one respect: I know T, and I
know the real atoms' L: 3.668 for 2^3S and 3.697 for 2^3P, NOTES 37d, 38d). What I had seen when this was
written: the direct rows for n = 2 to 6 (state only: x = -0.0276, -0.0187, -0.0141, -0.0113, -0.0094, and
x n^3/(n^2 - 1) = -0.0735, -0.0630, -0.0600, -0.0586, -0.0579, so the strength half follows the law with e near
1; the plain quadrature's norm guard at order 10 is 2e-11, 6e-11, 6e-9, 6e-8, 1e-7 for n = 2 to 6, which is why
the rule stops at n = 4); smoke rows on a tiny basis (Omega = 2, rungs 5 and 40; n = 2 whole, n = 3 its first
two families, n = 4 stopped before it printed), of which only the checks and closures were printed, never a
logarithmic sum.
  rows: R(n, Omega) = `build --n n --omega Omega`, ladder 5, 10, ..., 5120, order 8, a <= 1, check 3 at 512 bits.
      value rows R(2, 4), R(3, 4), R(4, 4); step rows R(2, 3), R(3, 3), R(4, 3).
  per n:  L(n) = ratio of R(n, 4)  (el2_p_split.k_sums);
      u(n) = 2 |L(n; Omega 4) - L(n; Omega 3)|                          (the families' step, doubled)
           + |1 - D_K,N/D_K2| * |ln(largest omega) - L(n)|               (missing weight, put at the ladder's top)
  VALUE: L_inf of the law with e = 0 on n = 3 and 4:  L_inf = [L(4) x(3) - L(3) x(4)]/[x(3) - x(4)].
  u(L_inf), added linearly:
      (a) the rows:  |w_3| u(3) + |w_4| u(4), w the weights of that formula (w_3 + w_4 = 1);
      (b) the law:   |L_inf - L_inf(three-point)|, the exact solve of the law with e free on n = 2, 3, 4;
      (c) the law's variable: |L_inf - L_inf'|, L_inf' the same two-point formula with (n^2 - 1)/n^3 in place of x(n).
  FALLBACK, fixed with the rule: n = 4 is the state the quadrature knows least well. If a row of n = 4 is
      missing or fails a guard while the rows of n = 2 and 3 pass, the value is the same two-point formula on
      n = 2 and 3, with u = (a) on those two + 2 (c) (term (b) cannot be formed; (c) is doubled in its place),
      and the record says that the fallback was used.
  guards (a failure: no value): on every row, per family, checks 1, 2, 3 at rule E2P's limits (1e-9, 1e-7,
      1e-7); |A_K,N/A_K - 1| <= 1e-3 and |D_K,N/D_K2 - 1| <= 2e-2 against the direct row of the same n at order
      10; the direct rows' norm guard 1e-8; the rows' own state energy within 1e-12 of -(Z^2/2)(1 + 1/n^2);
      every sum finite (without repulsion some levels are degenerate with the state: omega ln|omega| -> 0).
  READING, fixed with the rule (applied once):
      'the limit test passes'  if |L_inf - T| <= u and u <= (ln 2)/3;
      'the limit test fails'   if |L_inf - T| > 3 u;
      otherwise 'undecided'.
      Whatever the outcome, say whether a slip of ln 2 is excluded: | |L_inf - T| - ln 2 | > 3 u and |L_inf - T| < (ln 2)/2.
  NOT measured, and said in the record: the powers a and c of the steep sets, the cross channel, the ladder's
  two ends, the state's quadrature beyond the norm guard. An s-wave outer electron is not run (39f).

RULE PS2, WRITTEN AFTER RULE PS WAS APPLIED ONCE AND PUSHED BEFORE ITS ONE NEW ROW EXISTS. NOT BLIND: I know
every row of rule PS and its outcome. Rule PS used its fallback (n = 4 fails check 3, and at Omega = 3 its
closures) and gave L_inf = 3.6705 with u = 1.43, 'undecided': L(2) = 3.748 061 at Omega = 4 (Omega = 3:
3.748 278), L(3) = 3.723 006 at Omega = 4 (Omega = 3: 3.936 240), and 1.32 of the 1.43 is the step of n = 3
from Omega = 3 to 4 times its weight 3.09. Why that step is large (a reading of the families, after the
outcome): the steep sets have a + b + c <= Omega - 1, and two p electrons coupled to 3S^e are r1.r2 =
(r1^2 + r2^2 - r12^2)/2 times the spectator's own powers, so an np spectator needs the power n on r2: Omega >=
n + 1. Omega = 3 holds that for n = 2 and not for n = 3 (R(3, 3) misses 1.8 % of the strength where R(3, 4)
misses 0.03 %), and Omega = 4 does not hold it for n = 4. So R(3, 3) is not a row of the sequence that R(3, 4)
starts, and rule PS's step for n = 3 measured the wrong thing. I expect the step from Omega = 4 to 5 to be far
smaller and the outcome to lie near 3.67; that expectation is why this rule is not blind.
  rows: n = 2: value R(2, 4), step R(2, 3) (both exist and are known).
        n = 3: value R(3, 5) (NEW; `build --n 3 --omega 5`), step R(3, 4) (exists and is known).
  Everything else is rule PS's fallback, unchanged: L_inf = the two-point formula on n = 2 and 3;
  u(n) = 2 |L(value row) - L(step row)| + the value row's missing-weight term; u = |w_2| u(2) + |w_3| u(3) +
  2 |L_inf - L_inf'|; the same guards on the four rows; the same reading and the same sentence on a slip of ln 2.
  n = 4 is not in this rule: its first adequate row would be R(4, 5) with a step to R(4, 6), and its check 3
  fails for a reason not yet looked at.
"""
import argparse
import json
import math
import pathlib
import sys
from fractions import Fraction

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_p_pl2 as ep  # noqa: E402
import el2_p_split as es  # noqa: E402

Z = 2
ROWS = HERE / "el2_p_product_rows"
NS = (2, 3, 4)
OMEGA_VALUE, OMEGA_STEP = 4, 3
LIMITS = dict(es.LIMITS, energy=1e-12)


def exact_energy(n):
    return -Fraction(Z * Z, 2) * (1 + Fraction(1, n * n))


def frozen_core_strength(n):
    """D_fc = -(2Z/3) Q_3 with Q_3 = 2 Z^4/n^2 (exact for the product state; 32/n^2 at Z = 2)."""
    return -Fraction(2 * Z, 3) * Fraction(2 * Z**4, n * n)


def series_coefficients(n):
    """The radial polynomial of the np orbital, F(r) exp(Z r/n) = 1F1(2 - n; 4; 2 Z r/n), as exact fractions."""
    out, term = [], Fraction(1)
    for k in range(n - 1):
        out.append(term)
        term = term * (2 - n + k) / ((4 + k) * (k + 1)) * Fraction(2 * Z, n)
    return out


def product_state(n, prec=512):
    """The antisymmetrized product 1s.np at charge Z without repulsion, as a states.TripletState (exact
    eigenvector of T - Z V in pstate_set(n - 2, Z/n, Z)); st.exact as states.solve_state sets it."""
    import flint
    from pstate import build_components_p, pstate_set
    from solver import lowest_eigenvalue
    from states import TripletState
    assert n >= 2
    alpha, beta = Fraction(Z, n), Fraction(Z)
    basis = pstate_set(n - 2, alpha, beta)
    S, T, V, W = build_components_p(basis)
    H = T - Z * V
    energy, x = lowest_eigenvalue(H, S, exact_energy(n) - Fraction(1, 1000), prec=prec)
    st = TripletState(f"1s{n}p product, no repulsion", "P", basis, x, S=S, energy=energy, prec=prec)
    st.omega, st.sets, st.n = n - 2, [(alpha, beta)], n
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        xt = xa.transpose()

        def form(M):
            return (xt * flint.arb_mat(M) * xa)[0, 0] / st.s

        st.exact = {"T": form(T), "Q53": form(V) / 2, "Q7": form(W)}
    finally:
        flint.ctx.prec = old
    return st


def product_families(n, omega, rungs, cross=False, steep_omega=None, amax=1, cplus=0, spectators=(),
                     omega_family=None):
    """el2_p_pl2.families with the outer exponent 3/5 replaced by Z/n (the bulk pair and the steep sets'
    spectator). The test file checks that with '3/5' put back it IS el2_p_pl2.families."""
    return _families(str(Fraction(Z, n)), omega, rungs, cross, steep_omega, amax, cplus, spectators, omega_family)


def _families(outer, omega, rungs, cross=False, steep_omega=None, amax=1, cplus=0, spectators=(), omega_family=None):
    import pfam
    fs = pfam.family_set
    so = (omega if steep_omega is None else steep_omega) - 1
    om = {"S": omega + 1, "Pe": omega, "D": omega}
    om.update(omega_family or {})
    S, Pe, D = [], [], []
    for al, be in ((outer, "2"), ("5/2", "5/2")):
        S += fs("S", om["S"], al, be)
        Pe += fs("Pe", om["Pe"], al, be)
        D += fs("D", om["D"], al, be, "12")
        D += fs("D", om["D"], al, be, "11")
        if al != be:
            D += fs("D", om["D"], be, al, "11")

    def steep(fam, kap, other, cmax, kind=None, only_c=None):
        got = fs(fam, so, kap, other, kind) if kind else fs(fam, so, kap, other)
        if only_c is not None:
            return [(k, f) for k, f in got if f.a <= amax and f.c == only_c]
        return [(k, f) for k, f in got if f.a <= amax and f.c <= cmax]

    for kap in rungs:
        S += steep("S", kap, outer, 2 + cplus)
        S += steep("S", kap, "2", 1 + cplus)
        Pe += steep("Pe", kap, outer, 1 + cplus)
        D += steep("D", kap, outer, 1 + cplus, "12")
        D += steep("D", kap, "2", 1 + cplus, "11")
        if cross:
            S += steep("S", kap, "2", None, only_c=2 + cplus)
            Pe += steep("Pe", kap, "2", 1 + cplus)
            D += steep("D", kap, "2", 1 + cplus, "12")
            D += steep("D", kap, outer, 1 + cplus, "11")
        for sp in spectators:
            S += steep("S", kap, sp, 2 + cplus)
            Pe += steep("Pe", kap, sp, 1 + cplus)
            D += steep("D", kap, sp, 1 + cplus, "12")
            D += steep("D", kap, sp, 1 + cplus, "11")
    return {"S": S, "Pe": Pe, "D": D}


# ------------------------------------------------------------------------------------------------
# direct values on the state alone (no response row)

def direct_row(n, order=10):
    st = product_state(n)
    row = es.direct_row(st, order)
    dfc = float(frozen_core_strength(n))
    row.update(n=n, E_exact=float(exact_energy(n)), Q3_exact=float(Fraction(2 * Z**4, n * n)), D_fc=dfc,
               x=1 - dfc / row["D_K2"], x_scaled=(1 - dfc / row["D_K2"]) * n**3 / (n * n - 1))
    return row


def direct(args):
    rows = []
    for n in args.n:
        for order in args.orders:
            row = direct_row(n, order)
            rows.append(row)
            print(f"n = {n}, order {order}: norm {row['norm_rel']:+.1e}; A_K = {row['A_K']:.9f}; D_K2 = {row['D_K2']:.9f}; "
                  f"D_fc = {row['D_fc']:.9f}; x = {row['x']:+.6f}; x n^3/(n^2 - 1) = {row['x_scaled']:+.6f}", flush=True)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(
            {"state": "1s.np product, Z = 2, no repulsion", "label": "estimates (quadrature on the exact state)",
             "rows": rows}, indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# a row: el2_p_split.build on the product state, with W dropped from H

def build(args):
    import pfam
    import states
    st = product_state(args.n)
    keep = (states.solve_state, pfam.exact_components, ep.families)

    def solve_state(name, omega, prec=512, sets=None):
        return st

    def exact_components(family, basis, workers=1):
        S, T, V, W = keep[1](family, basis, workers=workers)
        return S, T, V, W - W

    def families(omega, rungs, **kw):
        return product_families(args.n, omega, rungs, **kw)

    out, args.out, args.omega_s = args.out, None, args.n - 2
    states.solve_state, pfam.exact_components, ep.families = solve_state, exact_components, families
    try:
        row = es.build(args)
    finally:
        states.solve_state, pfam.exact_components, ep.families = keep
    row["label"] = "W3b item 3, exploratory (estimates): a row of el2_p_split.py on the product state 1s.np, W dropped"
    row["driver"] = "el2_p_product.py"
    row["n"], row["E_exact"], row["outer_exponent"] = args.n, float(exact_energy(args.n)), str(Fraction(Z, args.n))
    if out:
        pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(out).write_text(json.dumps(row) + "\n")
    return row


# ------------------------------------------------------------------------------------------------
# rule PS

def target():
    """T = ln(Z^2 k_0/2) with our own ln k_0 of hydrogen 1s (el2_split.own_lnk0)."""
    import el2_split
    lnk0, _ = el2_split.own_lnk0()
    return math.log(Z * Z / 2) + lnk0


def two_point(L, x, pair=(3, 4)):
    """(L_inf, {n: weight}) of L(n) = L_inf + c x(n) on two n."""
    a, b = pair
    wa, wb = -x[b] / (x[a] - x[b]), x[a] / (x[a] - x[b])
    return wa * L[a] + wb * L[b], {a: wa, b: wb}


def three_point(L, x, ns=NS):
    """L_inf of L(n) = L_inf + c x(n) + (c e) x(n)/n^2 on three n (an exact linear solve)."""
    m = np.array([[1.0, x[n], x[n] / n**2] for n in ns])
    sol = np.linalg.solve(m, np.array([L[n] for n in ns]))
    return float(sol[0]), float(sol[1]), float(sol[2] / sol[1])


def apply_rule(rows, direct_rows, T, levels=None, name="rule PS"):
    """The docstring's rule PS with its fallback. rows: {(n, Omega): row}; direct_rows: rows of `direct_row`
    (order 10). Returns a dict whose 'value' is None when neither the rule nor its fallback can be formed."""
    levels = levels or {n: (OMEGA_VALUE, OMEGA_STEP) for n in NS}        # {n: (Omega of the value row, of the step row)}
    dk = {(r["n"], r["order"]): r for r in direct_rows}
    out = {"rows": {}, "guards": {}, "why": {}, "target": T, "levels": {str(n): list(v) for n, v in levels.items()}}
    why = {n: [] for n in levels}
    L, Lstep, u_n, x = {}, {}, {}, {}
    for n in levels:
        if (n, 10) not in dk:
            why[n].append(f"direct row n = {n}, order 10 missing")
            continue
        d = dk[(n, 10)]
        if not abs(d["norm_rel"]) <= LIMITS["norm"]:
            why[n].append(f"direct row n = {n}: norm guard {d['norm_rel']:.1e}")
        for om in levels[n]:
            if (n, om) not in rows:
                why[n].append(f"row n = {n}, Omega = {om} missing")
                continue
            row = rows[(n, om)]
            s = es.k_sums(row)
            g = es.checks(row)
            g["AK"] = abs(s["A_K_N"] / d["A_K"] - 1)
            g["DK"] = abs(s["D_K_N"] / d["D_K2"] - 1)
            g["energy"] = abs(row["E"] - float(exact_energy(n)))
            out["guards"][f"n{n}_O{om}"] = g
            for guard, v in g.items():                 # (a loop variable called `name` overwrote the rule's name
                if v is None or not v <= LIMITS[guard]:  # in the 'used' label of rule PS2's first print; no number changed)
                    why[n].append(f"row n = {n}, Omega = {om}: guard {guard} = {v}")
            if not all(math.isfinite(s[k]) for k in ("num", "ratio", "A_K_N", "D_K_N")):
                why[n].append(f"row n = {n}, Omega = {om}: a sum is not finite")
            out["rows"][f"n{n}_O{om}"] = dict(s, N=[p["N"] for p in row["families"].values()], n=n, omega=om)
            if om == levels[n][0]:
                L[n] = s["ratio"]
                u_n[n] = abs(1 - s["D_K_N"] / d["D_K2"]) * abs(math.log(s["omega_max"]) - s["ratio"])
                x[n] = d["x"]
            else:
                Lstep[n] = s["ratio"]
    out["why"] = {str(n): v for n, v in why.items() if v}
    have = [n for n in levels if n in L and n in Lstep]
    out["u_missing_weight"] = {str(n): u_n[n] for n in have}
    out["u_step"] = {str(n): 2 * abs(L[n] - Lstep[n]) for n in have}
    for n in have:
        u_n[n] += 2 * abs(L[n] - Lstep[n])
    out.update(L={str(n): L[n] for n in have}, L_step={str(n): Lstep[n] for n in have},
               u_n={str(n): u_n[n] for n in have}, x={str(n): x[n] for n in have})
    good = [n for n in levels if not why[n]]
    xs = {n: (n * n - 1) / n**3 for n in NS}
    if good == [2, 3, 4]:
        pair, out["used"] = (3, 4), f"{name} (n = 3, 4; three-point for the law)"
    elif 2 in good and 3 in good and 4 not in levels:
        pair, out["used"] = (2, 3), f"{name} (n = 2, 3; rule PS's fallback formula)"
    elif 2 in good and 3 in good:
        pair, out["used"] = (2, 3), "FALLBACK (n = 2, 3): a row of n = 4 is missing or fails a guard"
    else:
        out.update(value=None, used="nothing: no value", reading="no value (rows missing or a guard fails)",
                   ln2_slip_excluded=False)
        return out
    linf, w = two_point(L, x, pair)
    linf_alt, _ = two_point(L, xs, pair)
    u = {"a_rows": sum(abs(w[n]) * u_n[n] for n in w)}
    if pair == (3, 4):
        l3, c3, e3 = three_point(L, x)
        out["three_point"] = {"L_inf": l3, "c": c3, "e": e3}
        u["b_law"] = abs(linf - l3)
        u["c_variable"] = abs(linf - linf_alt)
    else:
        u["c_variable_doubled"] = 2 * abs(linf - linf_alt)
    out.update(pair=list(pair), weights={str(n): w[n] for n in w}, L_inf_alt=linf_alt, u_terms=u, u=sum(u.values()),
               c_two_point=(L[pair[0]] - L[pair[1]]) / (x[pair[0]] - x[pair[1]]), value=linf, gap=linf - T)
    gap, ln2 = abs(linf - T), math.log(2)
    if gap <= out["u"] and out["u"] <= ln2 / 3:
        out["reading"] = "the limit test passes"
    elif gap > 3 * out["u"]:
        out["reading"] = "the limit test fails"
    else:
        out["reading"] = "undecided"
    out["ln2_slip_excluded"] = bool(abs(gap - ln2) > 3 * out["u"] and gap < ln2 / 2)
    return out


PS2_LEVELS = {2: (4, 3), 3: (5, 4)}


def load_rows(levels=None):
    levels = levels or {n: (OMEGA_VALUE, OMEGA_STEP) for n in NS}
    rows = {}
    for n, oms in levels.items():
        for om in oms:
            p = ROWS / f"n{n}_O{om}.json"
            if p.exists():
                rows[(n, om)] = json.loads(p.read_text())
    return rows


def read(args):
    direct_rows = json.loads((HERE / "el2_p_product_direct.json").read_text())["rows"]
    T = target()
    levels = PS2_LEVELS if args.rule == "PS2" else None
    res = apply_rule(load_rows(levels), direct_rows, T, levels=levels, name="rule " + args.rule)
    lines = [f"W3b item 3 (exploratory; estimates), rule {args.rule}: RV1's limit test of N4 on the product state 1s.np, Z = 2, no repulsion",
             f"target T = ln(Z^2 k_0/2) = {T:.9f} (our own ln k_0)", ""]
    if res["rows"]:
        lines.append("row      N (S, Pe, D)       A_K,N        D_K,N        mean logarithm L   checks 1, 2, 3; A_K, D_K against direct")
        for key, r in res["rows"].items():
            g = res["guards"][key]
            c3 = "None" if g["check3"] is None else f"{g['check3']:.1e}"
            lines.append(f"{key:7s}  {str(r['N']):17s}  {r['A_K_N']:.9f}  {r['D_K_N']:.6f}  {r['ratio']:.6f}           "
                         f"{g['check1']:.1e}, {g['check2']:.1e}, {c3}; {g['AK']:.1e}, {g['DK']:.1e}")
        lines.append("")
    for k in res.get("L", {}):
        lines.append(f"n = {k}: x = {res['x'][k]:+.6f}; L = {res['L'][k]:.6f} at Omega {res['levels'][k][0]} "
                     f"(Omega {res['levels'][k][1]}: {res['L_step'][k]:.6f}); "
                     f"L - T = {res['L'][k] - T:+.6f}; u(n) = {res['u_n'][k]:.6f} "
                     f"(step {res['u_step'][k]:.6f}, missing weight {res['u_missing_weight'][k]:.6f})")
    lines += ["", "guards: " + ("all pass" if not res["why"] else "; ".join(w for v in res["why"].values() for w in v)),
              f"used: {res['used']}"]
    if res.get("value") is not None:
        lines += [f"two-point on n = {res['pair']}: L_inf = {res['value']:.6f}, weights {res['weights']}, c = {res['c_two_point']:+.4f}",
                  f"the same with (n^2 - 1)/n^3 for x: L_inf = {res['L_inf_alt']:.6f}"]
        if "three_point" in res:
            t3 = res["three_point"]
            lines.append(f"three-point (n = 2, 3, 4): L_inf = {t3['L_inf']:.6f}, c = {t3['c']:+.4f}, e = {t3['e']:+.4f}")
        lines += ["u: " + ", ".join(f"{k} {v:.6f}" for k, v in res["u_terms"].items()) + f"; sum {res['u']:.6f}",
                  f"L_inf - T = {res['gap']:+.6f};  ln 2 = {math.log(2):.6f};  (ln 2)/3 = {math.log(2) / 3:.6f}",
                  f"VALUE: L_inf = {res['value']:.6f}, u = {res['u']:.6f}"]
    lines.append(f"READING: {res['reading']}; a slip of ln 2 excluded: {res['ln2_slip_excluded']}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(res, indent=1) + "\n")
    if args.text:
        pathlib.Path(args.text).write_text(text)
    return res


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("direct")
    d.add_argument("--n", nargs="+", type=int, default=[2, 3, 4, 5, 6])
    d.add_argument("--orders", nargs="+", type=int, default=[10])
    d.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--n", type=int, required=True)
    b.add_argument("--omega", type=int, default=4)
    b.add_argument("--rungs", nargs="*", default=None)
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--workers", type=int, default=1)
    b.add_argument("--check3-prec", type=int, default=512)
    b.add_argument("--out")
    r = sub.add_parser("read")
    r.add_argument("--rule", choices=["PS", "PS2"], default="PS")
    r.add_argument("--out")
    r.add_argument("--text")
    args = ap.parse_args()
    if args.cmd == "direct":
        direct(args)
    elif args.cmd == "build":
        if args.rungs is None:
            args.rungs = ep.LADDER
        for k, v in dict(third=None, steep_omega=None, amax=1, cplus=0, cross=False, spectator=[], omega_family=[]).items():
            setattr(args, k, v)
        build(args)
    else:
        read(args)


if __name__ == "__main__":
    main()
