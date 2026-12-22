#!/usr/bin/env python3
"""W3 run 22 (helium 2^3P, E_L3): the second exponent pair, (5/2, 5/2), of the 3P^o family and of the three even
families, cut by cut from one build each (el3_p_chain.py, extended to these families in this run; NOTES.md
section 30). Every number is an **estimate**: differences of partial rows at the state Omega = 6, and
differences between two source vectors of the same functions. This script forms no E0(K), fits no row, gives no
value or estimate of E_L3, and compares nothing with a published number.

    python helium/w3/el3_p_explore_run22.py                      # writes helium/w3/el3_p_explore_run22.txt

The supersets (outside the repository; the chains are in el3_p_chain_rows/): run 18's selection of each family
and the pair (5/2, 5/2) to total power 16 with both electrons' powers capped at 4,
    superset --family Po --rule 1k:any:16:4:any:4     (761 functions; the plain functions only)
    superset --family Se|Pe|De --rule any:any:16:4:any:4     (722, 435, 911 functions)
each with a second source vector summed in another order (--chunk 7000 --workers 1 --matrices-from) for the
measured gap. The chains: t (the caps (4, 4) of the superset), t:a<=3,b<=3, t:a<=2,b<=2, and c:t<=8 (by the
power of r12 at total power 8).

WHAT IS READ. For an odd family the weights -(3/10) sigma^2 have one sign: every cut adds weight, and the
question is how fast the steps fall (run 20's two guesses of the tail, el3_p_explore_run20.tails). For an even
family the weights (2/10) alpha_u alpha_v have no sign: a cut may move a fitted limit either way, and what is
read is whether the cuts settle and how far they scatter (the spread of the fitted limit over the cuts from
total power 10 on, in one chain and over the three chains).
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_chain as chn  # noqa: E402
import el3_p_explore_run20 as r20  # noqa: E402
import el3_p_pl3 as drv  # noqa: E402

CHAINS = HERE / "el3_p_chain_rows"
OUT = HERE / "el3_p_explore_run22.txt"
FILES = {"Po": "S6_Po_b55_T16a4b4_guard", "Se": "S6_Se_b55_T16a4b4_guard", "Pe": "S6_Pe_b55_T16a4b4_guard",
         "De": "S6_De_b55_T16a4b4_guard"}
CAPS = {"t": "(4, 4)", "t:a<=3,b<=3": "(3, 3)", "t:a<=2,b<=2": "(2, 2)"}
SETTLED_FROM = 10      # the cuts from this total power on are compared with each other


def summary():
    """{family: {"base_N", "superset_N", "even", "chains": {text: {...}}, "spread_all", "mean_all"}}: for each
    chain the cuts' values, functions added, the change of kPt at k = 1e5 and of the fitted limit (LW on G9), its
    steps, the noise, the size of the measured gap and how far the guard reads; for the chains by total power the
    spread of the fitted limit over the cuts from SETTLED_FROM on and, if the last four steps have one sign,
    run 20's two guesses of the tail. "spread_all": over those cuts of the three chains by total power."""
    out = {}
    for fam, name in FILES.items():
        path = CHAINS / f"{name}.json"
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        ks = d["ks"]
        res = {"base_N": d["base_N"], "superset_N": d["superset_N"], "even": fam in drv.EVEN, "chains": {}}
        settled = []
        for c in d["chains"]:
            cuts = c["cuts"]
            fitted = [x["fitted_LW_G9"] for x in cuts]
            steps = [b - a for a, b in zip([0.0] + fitted, fitted)]
            e = {"values": [x["value"] for x in cuts], "added": [x["N"] - d["base_N"] for x in cuts],
                 "kPt": [x["dkPt"][ks.index(1e5)] for x in cuts], "kPt_100": [x["dkPt"][ks.index(100.0)] for x in cuts],
                 "fitted": fitted, "step": steps, "k_half": [x["k_half"] for x in cuts],
                 "dE0_3000": [x["dE0_3000"] for x in cuts],
                 "noise": [x["noise"]["rms"]["fitted_LW_G9"] for x in cuts] if "noise" in cuts[0] else None,
                 "gap": [abs(x["gap"]["fitted_LW_G9"]) for x in cuts] if "gap" in cuts[0] else None,
                 "read_to": c.get("read_to"), "lowest_omega": cuts[-1]["lowest_omega"],
                 "negative_omegas": sorted({x["negative_omegas"] for x in cuts})}
            if c["chain"] in CAPS:
                late = [f for v, f in zip(e["values"], fitted) if v >= SETTLED_FROM]
                settled += late
                e["spread"] = max(late) - min(late)
                e["one_sign"] = bool(all(s > 0 for s in steps) or all(s < 0 for s in steps))
                # the guesses of a tail assume steps of one sign that fall: an odd family only (its weights have
                # one sign). The steps of 3P^o are uneven (ratios 0.6 to 1.2), so beside run 20's two guesses
                # from the last four steps there is the geometric one from the last six.
                e["tails"] = r20.tails(steps, e["values"]) if e["one_sign"] and fam in drv.ODD else None
                if e["tails"] is not None:
                    r6 = (steps[-1] / steps[-6]) ** (1 / 5)
                    e["tails"]["ratio6"], e["tails"]["geometric6"] = r6, steps[-1] * r6 / (1 - r6)
            res["chains"][c["chain"]] = e
        if settled:
            res["spread_all"] = max(settled) - min(settled)
            res["mean_all"] = float(np.mean(settled))
        out[fam] = res
    return out


WHOLES = [
    ("3F^o's pair to power 8, 3P^o and 3D^o enlarged to power 6 (run 20)", ["S10_Fo_dp35_T4_b55_8", "S10_PoDo_dp35_b55_6_b1s6"]),
    ("3F^o's pair to power 18 with caps of 2 (the value's 3F^o family), 3P^o and 3D^o as before",
     ["S10_Fo_dp35_T4_b55_18a2b2", "S10_PoDo_dp35_b55_6_b1s6"]),
    # the three odd families proposed for the value (3P^o: the plain functions of the pair only)
    ("3F^o's pair to power 18 (caps of 2), 3P^o's and 3D^o's to power 16 (caps of 3)",
     ["S10_Fo_dp35_T4_b55_18a2b2", "S10_PoDo_dp35_T4_b55_16a3b3"]),
]


def offsets():
    """Run 18's pointwise diagnostic on whole rows at the state Omega = 10 (el3_p_explore_run20.offset: kPt minus
    our large-k form minus the scaled He+ remainder, on el3_p_explore_run19.KOFF; no fit, no E0(K), no value),
    with the three even families and the rungs of run 18's merged row and the odd families of `parts`."""
    import el3_p_explore_run19 as ex
    out = []
    for label, parts in WHOLES:
        if not all((ex.B / f"{n}.json").exists() for n in ["S10_O3_sel_merged"] + parts):
            continue
        row = ex.merged("S10_O3_sel_merged", parts)
        out.append({"label": label, "N": {f: q["N"] for f, q in row["families"].items()},
                    "offset": [float(v) for v in r20.offset(row)], "checks": drv.checks(row)})
    return out


def main():
    s = summary()
    L = ["W3 run 22 (2^3P, E_L3): the second exponent pair (5/2, 5/2) of 3P^o and of the even families, cut by cut",
         "(el3_p_explore_run22.py; state at Omega = 6). Estimates; differences of partial rows and of source vectors",
         "only: no E0(K), no fit of a row, no value of E_L3, nothing compared with a published number.",
         "Columns: the cut's total power (or power of r12); functions added; the change of the family's part of kPt at",
         "k = 100 and at k = 1e5; k_half; the change of a fitted limit with the linear term (LW on G9) against the",
         "base and its step from the cut before; the guard's noise; the size of the measured gap between two",
         "summations of the source vectors.", ""]
    for fam, res in s.items():
        L.append(f"{fam}: base {res['base_N']} functions, superset {res['superset_N']}"
                 + (" (an even family: weights of either sign)" if res["even"] else ""))
        for text, e in res["chains"].items():
            what = f"both electrons' powers at most {CAPS[text]}" if text in CAPS else "by the power of r12 at total power 8"
            L.append(f"  chain {text} ({what}); the guard reads to {e['read_to']}; lowest omega {e['lowest_omega']:+.2e}, "
                     f"negative omegas {e['negative_omegas']}")
            L.append("    %5s %5s %11s %11s %8s %10s %10s %8s %8s" % ("cut", "added", "dkPt(100)", "dkPt(1e5)", "k_half",
                                                                     "fitted", "step", "noise", "gap"))
            for i, v in enumerate(e["values"]):
                L.append("    %5d %5d %+11.3e %+11.3e %8s %+10.6f %+10.2e %8s %8s"
                         % (v, e["added"][i], e["kPt_100"][i], e["kPt"][i],
                            "-" if e["k_half"][i] is None else "%.3g" % e["k_half"][i], e["fitted"][i], e["step"][i],
                            "-" if e["noise"] is None else "%.1e" % e["noise"][i],
                            "-" if e["gap"] is None else "%.1e" % e["gap"][i]))
            if text in CAPS:
                t = e["tails"]
                L.append(f"    spread of the fitted limit over the cuts from power {SETTLED_FROM} on: {e['spread']:.2e}; "
                         + ("no guess of a tail (an even family, or steps of both signs)" if t is None else
                            f"the last four steps: mean ratio {t['ratio']:.2f}; guessed beyond the last cut: "
                            f"{t['geometric']:+.2e} if the ratio stays, "
                            + (f"{t['power_law']:+.2e} if they fall like the power -{t['exponent']:.1f} of the total power"
                               if np.isfinite(t["power_law"]) else
                               f"no finite guess from a power law (exponent -{t['exponent']:.1f})")
                            + f"; from the last six steps (mean ratio {t['ratio6']:.2f}): {t['geometric6']:+.2e}"))
        if "spread_all" in res:
            L.append(f"  over the cuts from power {SETTLED_FROM} on of the three chains by total power: mean "
                     f"{res['mean_all']:+.6f}, spread {res['spread_all']:.2e}")
        L.append("")
    off = offsets()
    if off:
        import el3_p_explore_run19 as ex
        L += ["The offset on whole rows at the state Omega = 10: kPt - (large-k form with our constants) - rho w_H",
              "(pointwise; no fit, no E0(K), no value). Rule A3P's u for A_3 is 1.45e-4.",
              "%-92s" % "row" + "".join("%11g" % k for k in ex.KOFF)]
        for o in off:
            L.append("%-92s" % o["label"] + "".join("%11.2e" % v for v in o["offset"]))
        L.append("")
    text = "\n".join(L)
    print(text)
    OUT.write_text(text + "\n")
    return text


if __name__ == "__main__":
    main()
