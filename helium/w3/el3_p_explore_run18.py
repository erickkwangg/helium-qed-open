#!/usr/bin/env python3
"""W3 run 18 (helium 2^3P, E_L3): diagnostics of the rows with selected rung functions (NOTES.md 26d to 26f).
Every number is an **estimate**. Pointwise quantities and differences of two rows only: this script forms no
E0(K), fits no row, gives no value or estimate of E_L3, and compares nothing with a published number. The
one-electron remainder w_H is our own exact response of He+(1s) (run 1; el3_tail.w_hydrogen).

    python helium/w3/el3_p_explore_run18.py            # writes helium/w3/el3_p_explore_run18.txt

It puts the partial rows of the three states together (el3_p_pl3.merge; the merged rows at Omega = 10 and 12
are written to el3_p_pl3_rows/), and prints for each: the built-in checks, the closures against the moments,
where the closures of A_3, F_3, G_3 differ from the direct integrals family by family, the remainder
w = kPt - (A_3 + B_3/sqrt k + C_3 ln k/k + D_3/k) with our constants against rho w_H, rho = B_3/B_3(He+), and
that difference as a difference of kPt itself (a constant there is weight missing at low energy, or an error of
A_3; it is not a remainder). Then the state's steps Omega 6 -> 10 -> 12, whole and family by family.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_pl3 as drv  # noqa: E402
import el3_tail  # noqa: E402

B = HERE / "el3_p_pl3_rows"
KS = np.array([100, 300, 1000, 3000, 1e4, 3e4, 1e5])


def load(name):
    return json.loads((B / name).read_text())


def merged(files, out=None):
    parts = [load(f) for f in files]
    row = parts[0]
    for p in parts[1:]:
        row = drv.merge(row, p, tuple(p["families"]))
    row["merged_from"]["files"] = list(files)
    row["rung_spec"] = {}
    for p in parts:
        row["rung_spec"].update(p.get("rung_spec", {}))
    if out:
        (B / out).write_text(json.dumps(row) + "\n")
    return row


def closure_gaps(row):
    """Per family: closure minus direct integral, in units of its contribution to A_3, F_3, G_3."""
    out = {}
    for fam, p in row["families"].items():
        c, d = p["closure"], p["direct"]
        if fam in drv.ODD:
            out[fam] = (-0.3 * (c["SS"] - d["SS"]), 0.3 * (c["tS"] - d["tS"]), -0.3 * (c["tt"] - d["tt"]))
        else:
            out[fam] = (0.2 * (c["uv"] - d["uv"]), -0.2 * (c["wv"] - d["wv"]), 0.2 * (c["wd"] - d["wd"]))
    return out


def family_kpt(row, fam, ks):
    """One family's part of kPt(k) of a row (whole or partial)."""
    om, W = drv.weights(row, family=fam)
    ks = np.atleast_1d(np.asarray(ks, float))
    return ks * np.sum(W / (om + ks[:, None]), axis=1)


def main():
    L = ["W3 run 18: diagnostics of the rows with selected rung functions (el3_p_explore_run18.py). Estimates; pointwise",
         "quantities and differences of two rows only: no E0(K), no fit of a row, no value of E_L3, nothing compared with a",
         "published number. w_H is our own exact response of He+(1s) (run 1).", ""]
    rows = {"6 (3D^o to total power 4)": load("S6_O3_sel_merged.json"),
            6: drv.merge(load("S6_O3_sel_merged.json"), load("S6_Do_dp35_T2.json"), ("Do",)),
            10: merged(["S10_PoDoFo_dp35.json", "S10_SePeDe_pp35_T4.json"], "S10_O3_sel_merged.json"),
            12: merged(["S12_PoFo_dp35_T4.json", "S12_Do_dp35_T2.json", "S12_SePeDe_pp35_T4.json"], "S12_O3_sel_merged.json")}
    c, _ = drv.constants()
    rho = el3_tail.rho(c["B3"])
    wh = np.array([el3_tail.w_hydrogen(float(k)) for k in KS])
    L += [f"rho = B_3(2^3P)/B_3(He+) = {rho:.6f}", "k:                    " + "".join("%12g" % k for k in KS),
          "rho w_H k^1.5:        " + "".join("%12.2f" % v for v in rho * wh * KS**1.5), ""]
    for om, row in rows.items():
        ch = drv.checks(row)
        fam = row["families"]
        L.append(f"state Omega = {om}: N_state = {row['N_state']}; families " + " + ".join(str(fam[k]["N"]) for k in fam))
        L.append(f"   norm {ch['norm']:.1e}; <L^2> - 2 {ch['L2']:.1e}; checks 1, 2, 3: {ch['check1']:.1e}, {ch['check2']:.1e}, "
                 f"{ch['check3']:.1e}; Thomas-Reiche-Kuhn {ch['trk']:.8f}; negative omegas {ch['negative_omegas']}")
        ref = ch["reference"]
        L.append(f"   reference state in 3P^o: omega {ref['omega']:+.2e}, overlap {ref['overlap']:.9f}, W_ref {ref['W']:.1e}")
        L.append("   closures against moments: " + "; ".join(f"{k} {row['closure'][k]:.6f} of {row['moments'][k]:.6f}" for k in ("G3", "F3", "A3")))
        gaps = closure_gaps(row)
        L.append("   closure minus direct, by family (A_3, F_3, G_3): "
                 + "; ".join(f"{k} {v[0]:+.6f} {v[1]:+.6f} {v[2]:+.7f}" for k, v in gaps.items()))
        w = drv.remainder(row, KS)
        L.append("   w k^1.5:              " + "".join("%12.2f" % v for v in w * KS**1.5))
        L.append("   (w - rho w_H) k^1.5:  " + "".join("%12.3f" % v for v in (w - rho * wh) * KS**1.5))
        L.append("   w - rho w_H:          " + "".join("%12.2e" % v for v in (w - rho * wh)))
        small = np.array([0.01, 0.1, 1, 3, 10])
        L.append("   direct form / kPt - 1 at k = 0.01, 0.1, 1, 3, 10: " + " ".join("%.1e" % v for v in drv.direct_kpt(row, small) / drv.kpt(row, small) - 1))
        L.append("")
    for a, b in ((6, 10), (10, 12), (6, 12)):
        ra, rb = rows[a], rows[b]
        L.append(f"the state's step Omega {a} -> {b} on the same families (alpha^7 m)")
        L.append("   change of kPt at k = " + ", ".join("%g" % k for k in drv.KGRID) + ":")
        L.append("      " + " ".join("%.2e" % v for v in drv.step(rb, ra)["kPt"]))
        L.append("   change of (2/3 pi) PV int_0^K kPt dk at K = 300, 1000, 2000, 3000: "
                 + " ".join("%+.5f" % (drv.PREF * (drv.low_integral(rb, K) - drv.low_integral(ra, K))) for K in (300, 1000, 2000, 3000)))
        L.append("   change of a fitted limit: " + "; ".join(f"{f} on {g} {drv.fitted_step(rb, ra, f, g):+.5f}" for f, g in drv.FITS))
        for fam in drv.ODD + drv.EVEN:
            L.append(f"   {fam}: K = 3000 {drv.PREF * (drv.low_integral(rb, 3000, family=fam) - drv.low_integral(ra, 3000, family=fam)):+.5f};"
                     f" LW on G9 {drv.fitted_step(rb, ra, 'LW', 'G9', family=fam):+.5f}; QW on G9 {drv.fitted_step(rb, ra, 'QW', 'G9', family=fam):+.5f};"
                     f" L on M {drv.fitted_step(rb, ra, 'L', 'M', family=fam):+.5f}")
        L.append("")
    # Addendum: does a family's bulk direction remove the constant offset? The change of that family's part of
    # kPt itself between two rows of one state (pointwise; the offset to remove is about +4.4e-4, so a family that
    # holds the missing weight must change kPt by about -4.4e-4 from k = 100 to 1e5).
    pairs = [("Do", "S6_Do_dp35_T2.json", "S6_Do_bulk4_dp35_T2.json"), ("Do", "S6_Do_dp35_T2.json", "S6_Do_bulk5_dp35_T2.json"),
             ("Se", "S6_Se_pp35_T5.json", "S6_Se_bulk5_pp35_T5.json"), ("Fo", "S6_Fo_dp35_T4.json", "S6_Fo_bulk4_dp35_T4.json"),
             ("De", "S6_De_pp35_T4.json", "S6_De_bulk4_pp35_T4.json")]
    L += ["the bulk sets and the offset: change of one family's part of kPt between two rows (state at Omega = 6)",
          "%-58s" % "family: row -> row" + "".join("%12g" % k for k in KS)]
    for fam, a, b in pairs:
        if not ((B / a).exists() and (B / b).exists()):
            continue
        ra, rb = load(a), load(b)
        d = family_kpt(rb, fam, KS) - family_kpt(ra, fam, KS)
        L.append("%-58s" % f"{fam}: {a[:-5]} -> {b[:-5]} ({ra['families'][fam]['N']} -> {rb['families'][fam]['N']})"
                 + "".join("%12.2e" % v for v in d))
    L.append("")
    text = "\n".join(L)
    print(text)
    (HERE / "el3_p_explore_run18.txt").write_text(text)


if __name__ == "__main__":
    main()
