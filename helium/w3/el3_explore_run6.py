#!/usr/bin/env python3
"""W3 run 6 (E_L3 of 2^3S), EXPLORATORY, written after rule E3a had given no value (its guard G3 failed for D_3):
which functions does the 3D basis lack? Every number is an estimate; nothing here is a value of E_L3 and nothing
is compared with a published number (the lead has not seen the published E_L3).

    python helium/w3/el3_explore_run6.py      # writes helium/w3/el3_explore_run6.txt

Each line pairs the 3P channel of the trial row T (S8/P5/D5) with one 3D row of the same state (Omega_S = 8), so
only the 3D basis changes: Omega_D = 3, 4, 5 on the family of rule E3a, and at Omega_D = 3 and 4 the family with
the other 3D channels on the rungs: 'x11' = kind '11' in the other order (the d wave on the electron that is not
steep, the steep electron in an s wave), 'x12' = kind '12' (a p wave on each electron), 'x' = both. Three more rows
at Omega_D = 4, one step each: 'a2' = powers a <= 2 of the steep electron, 'c2' = powers c <= 2 of r12, 'half' =
the ladder with half steps (el3_pl3.py's options --amax, --cmax, --ladder half). And two rows that separate the
rungs from the bulk sets (--rung-omega): 'D4_r7' = the bulk sets at Omega_D = 4 with the rungs as at Omega_D = 7;
'D7_r4' = the bulk sets at Omega_D = 7 with the rungs as at Omega_D = 4. Three more of that kind, added after the
run's journal entry was written: 'D8_r4', 'D9_r4' (larger bulk sets, the same rungs) and 'D7_r5'.
Columns: E0(K) of el3_rule.py at five K, and est = form L on grid M.
"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_pl3  # noqa: E402
import el3_rule  # noqa: E402

DROWS = ["S8_D3", "S8_D3_x", "S8_D4", "S8_D4_x11", "S8_D4_x12", "S8_D4_x", "S8_D4_a2", "S8_D4_c2", "S8_D4_half", "S8_D4_r7",
         "S8_D7_r4", "S8_D8_r4", "S8_D9_r4", "S8_D7_r5", "S8_P5_D5"]
KS = [50, 200, 1000, 2000, 5000]


def main():
    rows = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "el3_pl3_rows").glob("*.json"))}
    c, _ = el3_rule.load_constants()
    T = rows["S8_P5_D5"]
    L = ["W3 run 6, exploratory (after rule E3a gave no value): the 3D basis varied under the 3P channel of S8/P5/D5; estimates",
         "%-12s %5s %9s" % ("3D row", "N_D", "check 3") + "".join("%12g" % K for K in KS) + "         est   est - est(D4)"]
    est = {}
    for name in DROWS:
        if name not in rows:
            continue
        pair = el3_pl3.weights(T, rows[name])
        est[name] = el3_rule.est(pair, c)
    for name, e in est.items():
        r = rows[name]
        pair = el3_pl3.weights(T, r)
        L.append("%-12s %5d %9.1e" % (name, r["N_D"], max(abs(v) for v in r["check3_D_spectrum_minus_solve_relative"]))
                 + "".join("%12.4f" % el3_rule.e0(pair, K, c) for K in KS) + "  %10.4f" % e
                 + ("  %+10.4f" % (e - est["S8_D4"]) if "S8_D4" in est else ""))
    if {"S8_D3", "S8_D3_x", "S8_D4", "S8_D4_x"} <= set(est):
        L += ["", "step Omega_D 3 -> 4 without the other channels: %+.4f;  with them: %+.4f"
              % (est["S8_D4"] - est["S8_D3"], est["S8_D4_x"] - est["S8_D3_x"]),
              "the other channels at Omega_D = 3: %+.4f;  at Omega_D = 4: %+.4f"
              % (est["S8_D3_x"] - est["S8_D3"], est["S8_D4_x"] - est["S8_D4"])]
    if {"S8_D4", "S8_D4_x11", "S8_D4_x12", "S8_D4_x"} <= set(est):
        L.append("at Omega_D = 4: x11 alone %+.4f, x12 alone %+.4f, both %+.4f"
                 % (est["S8_D4_x11"] - est["S8_D4"], est["S8_D4_x12"] - est["S8_D4"], est["S8_D4_x"] - est["S8_D4"]))
    for name, what in (("S8_D4_a2", "a <= 2"), ("S8_D4_c2", "c <= 2"), ("S8_D4_half", "the half-step ladder"),
                       ("S8_D4_r7", "the rungs as at Omega_D = 7 (bulk at 4)"),
                       ("S8_D7_r4", "the bulk sets as at Omega_D = 7 (rungs at 4)")):
        if name in est and "S8_D4" in est:
            L.append("at Omega_D = 4: %s %+.4f (N_D = %d)" % (what, est[name] - est["S8_D4"], rows[name]["N_D"]))
    chain = [n for n in ("S8_D4", "S8_D7_r4", "S8_D8_r4", "S8_D9_r4") if n in est]
    if len(chain) > 1:
        L.append("bulk sets at Omega_D = 4, 7, 8, 9 with the rungs as at 4: " + ", ".join("%.4f" % est[n] for n in chain)
                 + ";  steps " + ", ".join("%+.4f" % (est[b] - est[a]) for a, b in zip(chain[:-1], chain[1:])))
    if "S8_D7_r5" in est and "S8_D7_r4" in est:
        L.append("bulk sets at Omega_D = 7: the rungs as at 5 instead of 4: %+.4f (N_D = %d)"
                 % (est["S8_D7_r5"] - est["S8_D7_r4"], rows["S8_D7_r5"]["N_D"]))
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el3_explore_run6.txt").write_text(text)


if __name__ == "__main__":
    main()
