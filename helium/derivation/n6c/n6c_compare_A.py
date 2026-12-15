#!/usr/bin/env python3
"""Task N6c, run 2 (addendum): compare the checker's numbers for the first term of delta H_A (n6c_alpha6_A.json, committed
and pushed in 677a54f before this script was written) with claim P-066(a)-(b) and P-065(g) (CLAIMS.md as of 677a54f),
typed in by the checker. Not blind (NOTES.md section 8a). The claim uses Omega = 8; so does this comparison.
Q19, Q20, Q9 follow from the pieces by the claim's identity <first term> = (Z/2) Q19 - (Z^2/8) Q20 - (1/4) Q9, which the
checker's pieces realize term by term (nuclear x pair = (Z/2) Q19, nuclear x nuclear = -(Z^2/8) Q20, pair x pair = -Q9/4).
Output: n6c_compare_A_output.txt, n6c_compare_A.json. Exploratory (D-010).
"""

import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT, ROWS = [], []
Z = 2


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


def row(claim, item, theirs, mine, tol):
    ok = abs(mine - theirs) <= tol
    ROWS.append({"claim": claim, "item": item, "claim_value": theirs, "checker_value": mine, "tol": tol,
                 "agree": bool(ok)})
    say(f"  {claim} {item:50s} claim {theirs:+.8g}  checker {mine:+.8g}  |diff| {abs(mine - theirs):.1e}"
        f"  tol {tol:.1e}  {'AGREE' if ok else 'DIFFER'}")


a = json.loads((HERE / "n6c_alpha6_A.json").read_text())
say("N6c run 2: the first term of delta H_A against P-066(a)-(b) and P-065(g); tolerance = half a unit of the printed"
    " digit + 1e-7 (quadrature and the checker's Omega change)")
want = {"2^3S": {"Q19": 0.0546349, "Q20": 0.0270824, "Q9": 0.0388615, "np": 0.03820, "pn": 0.01643, "nn": -0.01354,
                 "pp": -0.00972, "whole": 0.03138, "model": 0.03364, "ratio": [0.697, 0.947, 0.982, 0.9955]},
        "2^3P": {"Q19": 0.0753727, "Q20": 0.0903810, "Q9": 0.0479271, "np": 0.05323, "pn": 0.02215, "nn": -0.04519,
                 "pp": -0.01198, "whole": 0.01820, "model": 0.03406, "ratio": [-0.195, 0.562, 0.949, 0.9964]}}
for st, w in want.items():
    m = a[f"{st}_Omega8"]
    nn, np_, pn, pp = m["parts"]
    t7, t5, t4 = 0.5e-7 + 1e-7, 0.5e-5 + 1e-7, 0.5e-4 + 1e-7
    row("P-066(b)", f"{st} Q19 from the nuclear x pair pieces", w["Q19"], (np_ + pn) * 2 / Z, t7)
    row("P-066(b)", f"{st} Q20 from the nuclear x nuclear piece", w["Q20"], -8 * nn / Z**2, t7)
    row("P-066(b)", f"{st} Q9 from the pair x pair piece", w["Q9"], -4 * pp, t7)
    row("P-066(b)", f"{st} nuclear x pair, nearer electron", w["np"], np_, t5)
    row("P-066(b)", f"{st} nuclear x pair, farther electron", w["pn"], pn, t5)
    row("P-066(b)", f"{st} nuclear x nuclear", w["nn"], nn, t5)
    row("P-066(b)", f"{st} pair x pair", w["pp"], pp, t5)
    row("P-066(b)", f"{st} whole first term", w["whole"], m["total"], t5)
    row("P-066(b)", f"{st} model <4 pi delta(r1)/r2^2>/(24Z)", w["model"], m["model_exact"], t5)
    for R_, r_ in zip(["1.0", "2.0", "4.0", "10.0"], w["ratio"]):
        tol = 0.5e-3 if len(str(r_).split(".")[1]) == 3 else 0.5e-4
        row("P-066(b)", f"{st} whole over model at R = {R_}", r_, m["ratio"][R_], tol + 1e-6)
# P-065(g): the same nuclear x pair split, printed to five digits
row("P-065(g)", "2^3S nuclear x pair, nearer + farther (0.03820 + 0.01643)", 0.03820 + 0.01643,
    sum(a["2^3S_Omega8"]["parts"][1:3]), 1e-5)
row("P-065(g)", "2^3P nuclear x pair, nearer + farther (0.05323 + 0.02215)", 0.05323 + 0.02215,
    sum(a["2^3P_Omega8"]["parts"][1:3]), 1e-5)
n_ag = sum(r_["agree"] for r_ in ROWS)
say(f"Summary: {n_ag} of {len(ROWS)} rows agree.")
(HERE / "n6c_compare_A.json").write_text(json.dumps({"rows": ROWS}, indent=1))
(HERE / "n6c_compare_A_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_compare_A.json and n6c_compare_A_output.txt")
