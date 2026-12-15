#!/usr/bin/env python3
"""Task N6c run 3: comparison of the two-electron D3 (n6c_lowenergy_D3.json, pushed in 0feb8ba) with claim P-065(b), (d).

Written after reading P-065 (the numbers were committed and pushed first). Mapping to the claim's quantities:
  n(0) of both electrons = 2 Q1/(4 pi);  "core term" = Z^2 4 pi int (n - n(0) e^(-2Zr))/r^2 dr = 2 Z^2 I_nuc;
  "e-e force terms" = 2 <r12^-4> - 4Z <r^1.r^12/(r1^2 r12^2)> = (3/2) D3_eeA;  D3 = D3_A;  Delta E = -(2/3) alpha D3.
Tolerance: half a unit of the claim's last printed digit plus the change of my value from Omega = 8 to 10. For
Delta E a second test uses the claim's own Omega 8 -> 10 change as its uncertainty.
Usage: python3 helium/derivation/n6c/n6c_compare_D3.py   (instant)
Outputs: n6c_compare_D3_output.txt, n6c_compare_D3.json. Exploratory (D-010).
"""

import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


R = json.loads((HERE / "n6c_lowenergy_D3.json").read_text())
Z = 2


def mine(state, om):
    o = R[f"{state}_Omega{om}"]["NQ12"]
    return {"n0_both": 2 * o["n0"], "core": 2 * Z**2 * o["I_nuc"], "ee": 1.5 * o["D3_eeA"], "D3": o["D3_A"],
            "dE": o["dE_A"]}


# P-065(d) as printed (CLAIMS.md, read after 0feb8ba): value, last printed decimal place
CLAIM = {"2^3S": {"n0_both": (2.640710, 6), "core": (-1.0068, 4), "ee": (-0.0375, 4), "D3": (-0.6962, 4),
                  "dE": (0.00339, 5)},
         "2^3P": {"n0_both": (2.517722, 6), "core": (0.6483, 4), "ee": (-0.1556, 4), "D3": (0.3285, 4),
                  "dE": (-0.00160, 5)}}
CLAIM_OMEGA_CHANGE_DE = {"2^3S": -1.8e-5, "2^3P": -8.5e-5}

rows = []
say("P-065(b): formula D3 = (2/3)[Z^2 4 pi int (n - n(0) e^(-2Zr))/r^2 dr + 2<r12^-4> - 4Z<r^1.r^12/(r1^2 r12^2)>],"
    " n of both electrons, Delta E = -(2/3) alpha D3: the same as n6c_lowenergy_D3.py's variant A (each electron's own"
    " dipole; (4/3) Z^2 x 4 pi int over the per-electron density = (2/3) Z^2 x 4 pi int over both): agree")
rows.append({"item": "(b) formula and Delta E = -(2/3) alpha D3", "agree": True})
say("")
say("P-065(d), Omega = 10 (mine at Omega = 8 in brackets):")
for stt in ("2^3S", "2^3P"):
    m10, m8 = mine(stt, 10), mine(stt, 8)
    for k, (cv, dec) in CLAIM[stt].items():
        tol = 0.5 * 10.0 ** (-dec) + abs(m10[k] - m8[k])
        diff = m10[k] - cv
        ok = abs(diff) <= tol
        rows.append({"item": f"(d) {stt} {k}", "claim": cv, "mine": m10[k], "mine_Omega8": m8[k], "diff": diff,
                     "tol": tol, "agree": bool(ok)})
        say(f"  {stt} {k:8s}: claim {cv:+.{dec}f}, mine {m10[k]:+.7f} ({m8[k]:+.7f}); diff {diff:+.1e}, tol {tol:.1e}"
            f"  {'agree' if ok else 'DIFFER'}")
    # Delta E within the claim's own Omega dependence
    u = abs(CLAIM_OMEGA_CHANGE_DE[stt])
    d = m10["dE"] - CLAIM[stt]["dE"][0]
    ok = abs(d) <= u
    rows.append({"item": f"(d) {stt} dE within the claim's Omega change", "claim": CLAIM[stt]["dE"][0],
                 "mine": m10["dE"], "diff": d, "tol": u, "agree": bool(ok)})
    say(f"  {stt} dE within the claim's own Omega 8 -> 10 change ({u:.1e}): diff {d:+.1e}  {'agree' if ok else 'DIFFER'}")
    mc = m10["dE"] - m8["dE"]
    rows.append({"item": f"(d) {stt} Omega 8 -> 10 change of dE", "claim": CLAIM_OMEGA_CHANGE_DE[stt], "mine": mc,
                 "agree": bool(abs(mc - CLAIM_OMEGA_CHANGE_DE[stt]) <= 0.5e-5)})
    say(f"  {stt} Omega 8 -> 10 change of dE: claim {CLAIM_OMEGA_CHANGE_DE[stt]:+.1e}, mine {mc:+.1e}"
        f"  {'agree' if rows[-1]['agree'] else 'DIFFER'}")
# the cusp: kappa / (8 pi Z n0) = relative cusp error, against the claim's "2-4 x 10^-6"
for stt in ("2^3S", "2^3P"):
    for om in (8, 10):
        o = R[f"{stt}_Omega{om}"]["NQ12"]
        say(f"  cusp {stt} Omega = {om}: Z'/Z - 1 = {o['cusp_Zprime'] / Z - 1:+.1e} (claim: cusp error 2-4e-6)")
n = sum(r["agree"] for r in rows)
say("")
say(f"summary: {n} of {len(rows)} rows agree")

# A guess at the cause, tested on numbers (I may not read N6's code): the variational density has a cusp error,
# n'(0) + 2 Z n(0) = kap != 0, so 4 pi int (n - n(0) e^(-2Zr))/r^2 dr has a term 4 pi kap int e^(-2Zr)/r dr that
# diverges like 4 pi kap ln(1/r_min). n6c_lowenergy_D3.py removes it (the exact state has kap = 0). If instead it is
# kept with an effective log factor S, the core term shifts by 2 Z^2 (4 pi kap) S and Delta E by -(2/3) alpha (2/3) x
# that. Fit S to ONE number (the 2^3P core term at Omega = 10) and predict three others.
ALPHA = 1 / 137.035999084
k4 = {(s, om): R[f"{s}_Omega{om}"]["NQ12"]["kappa"] for s in ("2^3S", "2^3P") for om in (8, 10)}
S = (CLAIM["2^3P"]["core"][0] - mine("2^3P", 10)["core"]) / (2 * Z**2 * k4[("2^3P", 10)])


def unrep(s, om):
    m = mine(s, om)
    dcore = 2 * Z**2 * k4[(s, om)] * S
    return m["core"] + dcore, m["dE"] - (2 / 3) * ALPHA * (2 / 3) * dcore


hyp = {"S_fit": S, "predictions": {}}
say("")
say(f"hypothesis (cusp-error log term kept): S fitted to the 2^3P core term at Omega = 10: S = {S:.2f}"
    f" (= ln(1/(2 Z r_min)) - gamma for r_min = {pow(2.718281828, -S - 0.5772156649) / (2 * Z):.1e} a.u.)")
for label, pred, claim in (("2^3S core term, Omega = 10", unrep("2^3S", 10)[0], CLAIM["2^3S"]["core"][0]),
                           ("2^3S Omega 8 -> 10 change of dE", unrep("2^3S", 10)[1] - unrep("2^3S", 8)[1],
                            CLAIM_OMEGA_CHANGE_DE["2^3S"]),
                           ("2^3P Omega 8 -> 10 change of dE", unrep("2^3P", 10)[1] - unrep("2^3P", 8)[1],
                            CLAIM_OMEGA_CHANGE_DE["2^3P"]),
                           ("2^3P dE, Omega = 10", unrep("2^3P", 10)[1], CLAIM["2^3P"]["dE"][0])):
    hyp["predictions"][label] = {"predicted": pred, "claim": claim}
    say(f"  {label}: predicted {pred:+.6g}, claim {claim:+.6g}")
(HERE / "n6c_compare_D3.json").write_text(json.dumps({"rows": rows, "cusp_hypothesis": hyp}, indent=1))
(HERE / "n6c_compare_D3_output.txt").write_text("\n".join(OUT) + "\n")
