#!/usr/bin/env python3
"""R2c: arithmetic on the checker's own results (r2c_results.json) for the
report's "what the numbers say" section. Descriptive only: none of these
numbers is a verdict under the plan, and none changes the outcome.
EXPLORATORY (DEVIATIONS.md D-002).

Run: python3 helium/allorder-crosscheck/check-r2/r2c_notes.py
Writes r2c_notes_output.txt next to this file.
"""
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
STATES = ["2^3S_1", "2^3P_0", "2^3P_2"]


def main():
    r = json.loads((HERE / "r2c_results.json").read_text())
    out = ["# Output of r2c_notes.py (task R2c, checker), EXPLORATORY (D-002). Descriptive arithmetic only."]
    with mp.workdps(50):
        for s in STATES:
            p = r["primary"]["per_state"][s]
            D, U, um = mp.mpf(p["D"]), mp.mpf(p["U"]), mp.mpf(p["u_model"])
            Umin = mp.mpf(r["design"][s]["U_min"])
            Ds, us = mp.mpf(p["Dstar"]), mp.mpf(p["ustar"])
            f1 = r["X3"][s]["A-F1"]
            out.append(
                f"{s}: u_model/U = {mp.nstr(um / U, 3)}; |D|/U = {mp.nstr(abs(D) / U, 3)}; "
                f"|D|/U_min (U without u_model) = {mp.nstr(abs(D) / Umin, 3)}; "
                f"|D - D*| = {mp.nstr(abs(D - Ds), 4)} against U + u(D*) = {mp.nstr(U + us, 4)}; "
                f"D/D* = {mp.nstr(D / Ds, 3)}; chi2 of A-F1 = {mp.nstr(mp.mpf(f1['chi2']), 3)} "
                f"for {f1['dof']} dof, of A-F2 = {mp.nstr(mp.mpf(r['X3'][s]['A-F2']['chi2']), 3)} "
                f"for {r['X3'][s]['A-F2']['dof']} dof")
        j = r["primary"]["joint"]
        Db, Ub, Dsb, usb = (mp.mpf(j[k]) for k in ("Dbar", "Ubar", "Dstar_bar", "ustar_bar"))
        Umb = mp.fsum(mp.mpf(r["design"][s]["U_min"]) for s in STATES) / 3
        out.append(f"joint: |Dbar|/Ubar = {mp.nstr(abs(Db) / Ub, 3)}; |Dbar|/Ubar_min = {mp.nstr(abs(Db) / Umb, 3)}; "
                   f"|Dbar - D*bar| = {mp.nstr(abs(Db - Dsb), 4)} against Ubar + u*bar = {mp.nstr(Ub + usb, 4)}; "
                   f"Dbar/D*bar = {mp.nstr(Db / Dsb, 3)}")
        # how large u_model would have to be for each joint classification to change
        out.append(f"joint verdict would be 'disagree' if Ubar < |Dbar|/3 = {mp.nstr(abs(Db) / 3, 4)} "
                   f"and 'agree' if Ubar >= |Dbar| = {mp.nstr(abs(Db), 4)}; the joint gap test would leave "
                   f"'gap-compatible' if Ubar < |Dbar - D*bar| - u*bar = {mp.nstr(abs(Db - Dsb) - usb, 4)}")
    text = "\n".join(out) + "\n"
    (HERE / "r2c_notes_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
