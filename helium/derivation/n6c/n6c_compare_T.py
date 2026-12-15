#!/usr/bin/env python3
"""Task N6c, run 2: compare the checker's class-T alpha^6 numbers (n6c_alpha6_T.json, committed before this script was
written) with claim P-065(e) (CLAIMS.md as of 076cb20), typed in by the checker. Not blind: P-065 had been read
before n6c_alpha6_T.py was written (NOTES.md section 8). The claim uses Omega = 8; so does this comparison.
The PYP21 values of Q23 are as P-065(e) quotes them; the checker has not read PYP21's table itself.
Output: n6c_compare_T_output.txt, n6c_compare_T.json. Exploratory (D-010).
"""

import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT, ROWS = [], []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


def row(item, theirs, mine, tol):
    ok = abs(mine - theirs) <= tol
    ROWS.append({"claim": "P-065", "item": item, "claim_value": theirs, "checker_value": mine, "tol": tol,
                 "agree": bool(ok)})
    say(f"  P-065 {item:52s} claim {theirs:+.7g}  checker {mine:+.7g}  |diff| {abs(mine - theirs):.1e}"
        f"  tol {tol:.1e}  {'AGREE' if ok else 'DIFFER'}")


a6 = json.loads((HERE / "n6c_alpha6_T.json").read_text())
conv = a6["convergence_2^3S_Omega8_NQ16"]
uq = max(abs(conv["T_near"]), abs(conv["T_far"]), 1e-7)
say("N6c run 2: class T at alpha^6 against claim P-065(e); tolerance = half a unit of the printed digit + 1e-5"
    " (the claim's two quadratures) + the checker's 12 -> 16 node change")
want = {"2^3S": {"T_near": 0.10988, "T_far": 0.01538, "model": 0.10093, "Q23": 0.2437536,
                 "ratios": [1.376, 1.186, 1.092, 1.029, 1.013, 1.005, 1.002]},
        "2^3P": {"T_near": 0.10677, "T_far": 0.02224, "model": 0.10217, "Q23": 0.2792305,
                 "ratios": [1.094, 1.038, 1.026, 1.017, 1.011, 1.005, 1.002]}}
pyp = {"2^3S": 0.243754, "2^3P": 0.279229}
for st, w in want.items():
    m = a6[f"{st}_Omega8"]
    row(f"{st} nearer-electron current", w["T_near"], m["T_near"], 0.5e-5 + 1e-5 + uq)
    row(f"{st} farther-electron current", w["T_far"], m["T_far"], 0.5e-5 + 1e-5 + uq)
    row(f"{st} model <4 pi delta(r1)/r2^2>/(8Z)", w["model"], m["model_exact"], 0.5e-5)
    row(f"{st} <p1 r12^-2 p1> (the claim's script)", w["Q23"], m["Q23"], 0.5e-7 + 1e-5)
    row(f"{st} <p1 r12^-2 p1> (PYP21 Table 4 as quoted)", pyp[st], m["Q23"], 0.5e-6 + abs(conv["Q23"]) + 1e-6)
    m10 = a6[f"{st}_Omega10"]
    row(f"{st} same at Omega = 10, u = 2 x Omega change (added)", pyp[st], m10["Q23"],
        0.5e-6 + 2 * abs(m10["Q23"] - m["Q23"]))
    for R_, r_ in zip(["1.0", "1.5", "2.0", "3.0", "4.0", "6.0", "10.0"], w["ratios"]):
        row(f"{st} nearer current over model at R = {R_}", r_, m["ratio_near"][R_], 0.5e-3 + conv["ratio_max"])
n_ag = sum(r_["agree"] for r_ in ROWS)
say(f"Summary: {n_ag} of {len(ROWS)} rows agree.")
(HERE / "n6c_compare_T.json").write_text(json.dumps({"rows": ROWS}, indent=1))
(HERE / "n6c_compare_T_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_compare_T.json and n6c_compare_T_output.txt")
