#!/usr/bin/env python3
"""W3 run 19 (helium 2^3P, E_L3): where the weight behind run 18's constant offset sits (NOTES.md section 27).
Every number is an **estimate**. Pointwise quantities and differences of two rows only: this script forms no
E0(K), fits no row, gives no value or estimate of E_L3, and compares nothing with a published number. The
one-electron remainder w_H is our own exact response of He+(1s) (run 1; el3_tail.w_hydrogen).

    python helium/w3/el3_p_explore_run19.py            # writes helium/w3/el3_p_explore_run19.txt

Part 1: for each pair of partial rows of one state that differ in one family's bulk functions, the change of
that family's part of kPt(k) on a grid of k, the photon energy k_half at which half of the change at k = 1e5 is
reached (for one pole of weight dW at omega_0 the change is dW k/(omega_0 + k), so k_half = omega_0), the change
of the family's lowest omega, of its part of (2/3 pi) PV int_0^K kPt dk at K = 3000 and of a fitted limit with
the linear term (LW on G9) and without (L on M). The offset to remove is about +4.4e-4 in kPt, flat from k = 100
to 1e5 (run 18, NOTES.md 26f): functions that hold the missing weight change kPt by a negative constant there.
Part 2: the offset itself, kPt - (large-k form with our constants) - rho w_H, on whole rows put together by
el3_p_pl3.merge (only if every family is there for that state).
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_pl3 as drv  # noqa: E402

B = HERE / "el3_p_pl3_rows"
KS = np.array([1, 10, 30, 100, 300, 1000, 1e4, 1e5])
KOFF = np.array([100, 300, 1000, 3000, 1e4, 3e4, 1e5])

# (family, base row, row): the base is the family's selection of run 18 at the same state
PAIRS = [
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_bulk4_dp35_T4"),            # run 18
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_bulk5_dp35_T4"),
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b112k5"),           # (3/5, 2): the d wave on 2, the p wave on 3/5, powers 4, 5
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b111s5"),           # (3/5, 2): the s wave on 2, the f wave on 3/5, powers 4, 5
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_bcross4"),          # (3/5, 2): the other two channels, power 4
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b55_4"),            # (5/2, 5/2): power 4
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b55_112_6"),        # (5/2, 5/2): the kind 112 (d, p), powers 4 to 6
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b55_111_6"),        # (5/2, 5/2): the kind 111 (f, s), powers 4 to 6
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b55_6"),            # (5/2, 5/2): both kinds, powers 4 to 6
    ("Fo", "S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_6"),         # the same with the state at Omega = 10
    ("Fo", "S6_Fo_dp35_T4", "S6_Fo_dp35_T4_b55_8"),            # (5/2, 5/2): both kinds, powers 4 to 8 (addendum)
    ("Fo", "S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_8"),         # the same with the state at Omega = 10 (addendum)
    ("Po", "S6_Po_dp35_T4", "S6_Po_bulk5_dp35_T4"),
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b1s6"),             # (3/5, 2): the s wave on 2, the p wave on 3/5, powers 4 to 6
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6"),            # (5/2, 5/2): powers 4 to 6
    ("Do", "S6_Do_dp35_T2", "S6_Do_dp35_T2_b55_6"),            # (5/2, 5/2): powers 4 to 6
    ("Pe", "S6_Pe_pp35_T4", "S6_Pe_bulk5_pp35_T4"),
    ("Do", "S6_Do_dp35_T2", "S6_Do_bulk5_dp35_T2"),            # run 18
    ("Se", "S6_Se_pp35_T5", "S6_Se_bulk5_pp35_T5"),            # run 18
    ("De", "S6_De_pp35_T4", "S6_De_bulk4_pp35_T4"),            # run 18
]


def load(name):
    return json.loads((B / f"{name}.json").read_text())


def family_kpt(row, fam, ks):
    """One family's part of kPt(k) of a row (whole or partial)."""
    om, W = drv.weights(row, family=fam)
    ks = np.atleast_1d(np.asarray(ks, float))
    return ks * np.sum(W / (om + ks[:, None]), axis=1)


def closure_a3_part(part, fam):
    """A family's part of the closure of A_3: the limit of its part of kPt(k) for k above every omega. For an
    odd family it is -(3/10) times the squared norm of the source's projection on the family's functions, so
    it cannot rise when functions are added."""
    return -0.3 * part["closure"]["SS"] if fam in drv.ODD else 0.2 * part["closure"]["uv"]


def k_half(row, base, fam, top=1e5):
    """The k at which the change of the family's part of kPt reaches half of its value at `top` (bisection in
    ln k between 1e-3 and top; None if the change is not of one sign there or does not cross)."""
    full = (family_kpt(row, fam, top) - family_kpt(base, fam, top))[0]

    def g(lnk):
        return (family_kpt(row, fam, math_exp(lnk)) - family_kpt(base, fam, math_exp(lnk)))[0] - 0.5 * full

    lo, hi = np.log(1e-3), np.log(top)
    if full == 0 or g(lo) * g(hi) > 0:
        return None
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return float(np.exp(0.5 * (lo + hi)))


def math_exp(x):
    return float(np.exp(x))


def bulk_steps(pairs=PAIRS):
    out = []
    for fam, a, b in pairs:
        if not ((B / f"{a}.json").exists() and (B / f"{b}.json").exists()):
            continue
        ra, rb = load(a), load(b)
        if ra["omega_s"] != rb["omega_s"] or (ra["points"], ra["order"]) != (rb["points"], rb["order"]):
            raise ValueError(f"{a} and {b} differ in the state or in the quadrature rule")
        pa, pb = ra["families"][fam], rb["families"][fam]
        ch = drv.checks(rb)
        out.append({"family": fam, "base": a, "row": b, "N": [pa["N"], pb["N"]],
                    "bulk_spec": rb.get("bulk_spec", {}).get(fam), "omega": [ra["omega"], rb["omega"]],
                    "lowest_omega": [pa["lowest_omega"], pb["lowest_omega"]],
                    "dkPt": [float(v) for v in family_kpt(rb, fam, KS) - family_kpt(ra, fam, KS)],
                    "dclosure": closure_a3_part(pb, fam) - closure_a3_part(pa, fam),
                    "k_half": k_half(rb, ra, fam),
                    "dE0_3000": drv.PREF * (drv.low_integral(rb, 3000, family=fam) - drv.low_integral(ra, 3000, family=fam)),
                    "fitted_LW_G9": drv.fitted_step(rb, ra, "LW", "G9", family=fam),
                    "fitted_L_M": drv.fitted_step(rb, ra, "L", "M", family=fam),
                    "check3": ch["check3"], "check1": ch["check1"], "negative_omegas": ch["negative_omegas"][fam],
                    "seconds": rb["seconds"]["total"]})
    return out


def offset(row):
    """kPt - (large-k form with our constants) - rho w_H on KOFF: run 18's pointwise diagnostic (no fit)."""
    import el3_tail
    c, _ = drv.constants()
    rho = el3_tail.rho(c["B3"])
    wh = np.array([el3_tail.w_hydrogen(float(k)) for k in KOFF])
    return drv.remainder(row, KOFF) - rho * wh


def merged(base, parts):
    row = load(base)
    for name in parts:
        p = load(name)
        row = drv.merge(row, p, tuple(p["families"]))
    return row


def main():
    L = ["W3 run 19: the bulk functions and the constant offset of run 18 (el3_p_explore_run19.py). Estimates; pointwise",
         "quantities and differences of two rows only: no E0(K), no fit of a row, no value of E_L3, nothing compared with a",
         "published number. The offset to remove is about +4.4e-4 in kPt, flat from k = 100 to 1e5.", "",
         "Part 1. Change of one family's part of kPt between two partial rows (the state at Omega = 6 unless the name says",
         "otherwise). k_half: the k where half of the change at k = 1e5 is reached (one pole at omega_0: k_half = omega_0).", ""]
    steps = bulk_steps()
    for s in steps:
        what = f"bulk Omega {s['omega'][0]} -> {s['omega'][1]}" if s["omega"][0] != s["omega"][1] else f"bulk selection {s['bulk_spec']}"
        L.append(f"{s['family']}: {s['base']} -> {s['row']} ({s['N'][0]} -> {s['N'][1]} functions; {what})")
        L.append("   k:            " + "".join("%11g" % k for k in KS))
        L.append("   change of kPt:" + "".join("%11.2e" % v for v in s["dkPt"])
                 + ("" if s["k_half"] is None else f"    k_half = {s['k_half']:.3g}"))
        L.append(f"   change of the family's part of the closure of A_3: {s['dclosure']:+.3e}")
        L.append(f"   lowest omega {s['lowest_omega'][0]:.6f} -> {s['lowest_omega'][1]:.6f}; low integral at K = 3000 {s['dE0_3000']:+.5f}; "
                 f"fitted limit {s['fitted_LW_G9']:+.5f} (LW on G9), {s['fitted_L_M']:+.5f} (L on M); check 3 {s['check3']:.1e}"
                 + ("" if s["check1"] is None else f", check 1 {s['check1']:.1e}") + f"; {s['seconds']:.0f} s")
    L.append("")
    # Part 2: the offset on whole rows
    wholes = [("state Omega = 6, run 18's selected families (3D^o to total power 2)", "S6_O3_sel_merged", ["S6_Do_dp35_T2"]),
              ("state Omega = 6, with 3F^o at bulk Omega = 5", "S6_O3_sel_merged", ["S6_Do_dp35_T2", "S6_Fo_bulk5_dp35_T4"]),
              ("state Omega = 6, with 3F^o and 3P^o at bulk Omega = 5", "S6_O3_sel_merged",
               ["S6_Do_dp35_T2", "S6_Fo_bulk5_dp35_T4", "S6_Po_bulk5_dp35_T4"]),
              ("state Omega = 6, with (5/2, 5/2) to 6 in 3F^o", "S6_O3_sel_merged", ["S6_Do_dp35_T2", "S6_Fo_dp35_T4_b55_6"]),
              ("state Omega = 6, with (5/2, 5/2) to 6 in 3F^o, 3D^o, 3P^o", "S6_O3_sel_merged",
               ["S6_Do_dp35_T2_b55_6", "S6_Fo_dp35_T4_b55_6", "S6_Po_dp35_T4_b55_6"]),
              ("state Omega = 10, run 18's selected families", "S10_O3_sel_merged", []),
              ("state Omega = 10, with (5/2, 5/2) to 6 in 3F^o", "S10_O3_sel_merged", ["S10_Fo_dp35_T4_b55_6"]),
              ("state Omega = 10, with (5/2, 5/2) to 8 in 3F^o (addendum)", "S10_O3_sel_merged", ["S10_Fo_dp35_T4_b55_8"]),
              ("state Omega = 12, run 18's selected families", "S12_O3_sel_merged", [])]
    L += ["Part 2. The offset on whole rows: kPt - (large-k form with our constants) - rho w_H (pointwise; no fit).",
          "%-72s" % "row" + "".join("%11g" % k for k in KOFF)]
    for label, base, parts in wholes:
        if not all((B / f"{n}.json").exists() for n in [base] + parts):
            continue
        row = merged(base, parts)
        L.append("%-72s" % label + "".join("%11.2e" % v for v in offset(row)))
    L.append("")
    text = "\n".join(L)
    print(text)
    (HERE / "el3_p_explore_run19.txt").write_text(text)
    return steps


if __name__ == "__main__":
    main()
