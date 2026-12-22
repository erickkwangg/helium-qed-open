#!/usr/bin/env python3
"""W3 run 20 (helium 2^3P, E_L3): the two 3P^o selections together, the three odd families enlarged on one
whole row with the state at Omega = 10, and the offset of run 18 read on it (NOTES.md section 28).
Every number is an **estimate**. Pointwise quantities and differences of two rows only: this script forms no
E0(K), fits no row, gives no value or estimate of E_L3, and compares nothing with a published number. The
one-electron remainder w_H is our own exact response of He+(1s) (run 1; el3_tail.w_hydrogen).

    python helium/w3/el3_p_explore_run20.py            # writes helium/w3/el3_p_explore_run20.txt

Part 1: steps of one family between two partial rows, read as in run 19 (el3_p_explore_run19.bulk_steps).
Part 2: the offset kPt - (large-k form with our constants) - rho w_H on whole rows put together by
el3_p_pl3.merge, and its size against rule A3P's u for A_3.
The nested selections of the 3F^o family (el3_p_chain.py) have their own table, el3_p_chain_rows/*.txt.
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_pl3 as drv  # noqa: E402
import el3_p_explore_run19 as ex  # noqa: E402

PAIRS = [
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6"),            # run 19: (5/2, 5/2), powers 4 to 6
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b1s6"),             # run 19: (3/5, 2), the outer p wave, powers 4 to 6
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6_b1s6"),       # run 20: both together
    ("Po", "S6_Po_dp35_T4", "S6_Po_bulk5_dp35_T4"),            # run 19: the bulk sets raised as a whole
    ("Po", "S10_PoDoFo_dp35", "S10_PoDo_dp35_b55_6_b1s6"),     # run 20: both together, the state at Omega = 10
    ("Do", "S6_Do_dp35_T2", "S6_Do_dp35_T2_b55_6"),            # run 19
    ("Do", "S10_PoDoFo_dp35", "S10_PoDo_dp35_b55_6_b1s6"),     # run 20: the same with the state at Omega = 10
    ("Fo", "S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_8"),         # run 19 (addendum)
    ("Fo", "S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_10"),        # run 20: the pair to power 10, if the row is there
]

WHOLES = [
    ("state Omega = 10, run 18's selected families", "S10_O3_sel_merged", []),
    ("with (5/2, 5/2) to 8 in 3F^o (run 19)", "S10_O3_sel_merged", ["S10_Fo_dp35_T4_b55_8"]),
    ("with that and the enlarged 3P^o and 3D^o (one row)", "S10_O3_sel_merged",
     ["S10_Fo_dp35_T4_b55_8", "S10_PoDo_dp35_b55_6_b1s6"]),
    ("the same with (5/2, 5/2) to 10 in 3F^o", "S10_O3_sel_merged",
     ["S10_Fo_dp35_T4_b55_10", "S10_PoDo_dp35_b55_6_b1s6"]),
]


_TAIL = {}


def offset(row):
    """run 19's reading, el3_p_explore_run19.offset, with the one-electron remainder computed once."""
    import numpy as np
    if not _TAIL:
        import el3_tail
        c, _ = drv.constants()
        _TAIL["rho_wh"] = el3_tail.rho(c["B3"]) * np.array([el3_tail.w_hydrogen(float(k)) for k in ex.KOFF])
    return drv.remainder(row, ex.KOFF) - _TAIL["rho_wh"]


def offsets():
    out = []
    for label, base, parts in WHOLES:
        if not all((ex.B / f"{n}.json").exists() for n in [base] + parts):
            continue
        row = ex.merged(base, parts)
        out.append({"label": label, "N": {f: p["N"] for f, p in row["families"].items()},
                    "offset": [float(v) for v in offset(row)], "checks": drv.checks(row),
                    "closure_A3": row["closure"]["A3"], "moment_A3": row["moments"]["A3"]})
    return out


def main():
    L = ["W3 run 20: the enlarged odd families together (el3_p_explore_run20.py). Estimates; pointwise quantities and",
         "differences of two rows only: no E0(K), no fit of a row, no value of E_L3, nothing compared with a published number.", "",
         "Part 1. Change of one family's part of kPt between two partial rows. k_half: the k where half of the change at",
         "k = 1e5 is reached.", ""]
    steps = ex.bulk_steps(PAIRS)
    for s in steps:
        L.append(f"{s['family']}: {s['base']} -> {s['row']} ({s['N'][0]} -> {s['N'][1]} functions; "
                 + (f"bulk Omega {s['omega'][0]} -> {s['omega'][1]}" if s["omega"][0] != s["omega"][1] else f"bulk selection {s['bulk_spec']}") + ")")
        L.append("   k:            " + "".join("%11g" % k for k in ex.KS))
        L.append("   change of kPt:" + "".join("%11.2e" % v for v in s["dkPt"])
                 + ("" if s["k_half"] is None else f"    k_half = {s['k_half']:.3g}"))
        L.append(f"   lowest omega {s['lowest_omega'][0]:+.3e} -> {s['lowest_omega'][1]:+.3e}; low integral at K = 3000 {s['dE0_3000']:+.5f}; "
                 f"fitted limit {s['fitted_LW_G9']:+.5f} (LW on G9), {s['fitted_L_M']:+.5f} (L on M); check 3 {s['check3']:.1e}; "
                 f"negative omegas {s['negative_omegas']}; {s['seconds']:.0f} s")
    _, cu = drv.constants()
    L += ["", "Part 2. The offset on whole rows, state at Omega = 10: kPt - (large-k form with our constants) - rho w_H",
          f"(pointwise; no fit). Rule A3P's u for A_3 is {cu['A3']:.3e}.",
          "%-56s" % "row" + "".join("%11g" % k for k in ex.KOFF)]
    offs = offsets()
    for o in offs:
        L.append("%-56s" % o["label"] + "".join("%11.2e" % v for v in o["offset"]))
        L.append("    functions " + ", ".join(f"{f} {n}" for f, n in o["N"].items())
                 + f"; check 3 {o['checks']['check3']:.1e}; Thomas-Reiche-Kuhn {o['checks']['trk']:.6f}; "
                 f"closure of A_3 {o['closure_A3']:.5f} of the state's moment {o['moment_A3']:.5f}")
    L.append("")
    text = "\n".join(L)
    print(text)
    (HERE / "el3_p_explore_run20.txt").write_text(text)
    return steps, offs


if __name__ == "__main__":
    main()
