"""R3c (blind checker), run 16: the infinite-mass m alpha^5 row of helium 2³S, He(2³S) minus He⁺(1s), formed as NOTES.md 6m
says (PPY17 = arXiv:1704.06902v4, its H^(5), eq. (18) by my count of the source).

    E5 = A + B L,  L = ln(alpha^-2),  in units of m alpha^5;
    He(2³S):  (4Z/3)(19/30 + L - ln k0) <sum_a delta(r_a)> - (7/(6 pi)) <r^-3>,   <sum_a delta(r_a)> = Q1/(2 pi);
    He⁺(1s):  (4Z/3)(19/30 + L - ln k0(1s; Z)) Z^3/pi,   ln k0(1s; Z) = ln k0(1s; 1) + 2 ln Z.

Inputs: ln k0 from rule LK-2 (out/lk_rule2.json, NOTES.md 6r; run 16 read rule LK-1's file, which gave no value; no row
without a value), Q1 from run 1 (results_m6.json), <r^-3> at S(16)
(out/eq_single_16_std.json), ln k0(1s; 1) = 2.98412856 from JM05 (arXiv:quant-ph/0504002v1, its table, n = 1, l = 0).
u is added linearly over the inputs. Every number is an estimate. It reads no published value of the row and no lead value.

Run from the repository root:  python helium/checks/r3c/m5_row.py   (-> out/m5_row.json)
"""
import json
import os

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
mp.mp.dps = 30

Z = 2
LNK0_1S_H = mp.mpf("2.98412856")     # JM05, arXiv:quant-ph/0504002v1, table, n = 1, l = 0
U_LNK0_1S_H = mp.mpf("5e-9")         # half a unit of the last printed digit
RULE_FILE = "lk_rule2.json"         # run 17: rule LK-2 (NOTES.md 6r); LK-1 gave no value
R3_STEPS = [mp.mpf("-1.65e-8"), mp.mpf("-4.0e-9"), mp.mpf("-1.0e-9"), mp.mpf("-2.7e-10")]   # 6m, for the record


def form(lnk0, u_lnk0, Q1, u_Q1, r3, u_r3, lnk0_h=LNK0_1S_H, u_lnk0_h=U_LNK0_1S_H):
    """(A, B, u_A, u_B, parts) of E5 = A + B L for He(2³S) minus He⁺(1s)."""
    lnk0, u_lnk0, Q1, u_Q1, r3, u_r3 = (mp.mpf(v) for v in (lnk0, u_lnk0, Q1, u_Q1, r3, u_r3))
    c = mp.mpf(4 * Z) / 3
    dsum = Q1 / (2 * mp.pi)                        # <sum_a delta(r_a)> of 2³S
    dHe = mp.mpf(Z) ** 3 / mp.pi                   # <delta(r)> of He⁺(1s)
    lnk0_ion = lnk0_h + 2 * mp.log(Z)
    he_A = c * (mp.mpf(19) / 30 - lnk0) * dsum - 7 / (6 * mp.pi) * r3
    ion_A = c * (mp.mpf(19) / 30 - lnk0_ion) * dHe
    A = he_A - ion_A
    B = c * (dsum - dHe)
    u_A = (c * dsum * u_lnk0 + c * abs(mp.mpf(19) / 30 - lnk0) * u_Q1 / (2 * mp.pi)
           + 7 / (6 * mp.pi) * u_r3 + c * dHe * u_lnk0_h)
    u_B = c * u_Q1 / (2 * mp.pi)
    parts = {"He_A": he_A, "HeII_A": ion_A, "He_B": c * dsum, "HeII_B": c * dHe,
             "u_A_from_lnk0": c * dsum * u_lnk0, "u_A_from_Q1": c * abs(mp.mpf(19) / 30 - lnk0) * u_Q1 / (2 * mp.pi),
             "u_A_from_r3": 7 / (6 * mp.pi) * u_r3, "u_A_from_lnk0_1s": c * dHe * u_lnk0_h}
    return A, B, u_A, u_B, parts


def main():
    with open(os.path.join(OUT, RULE_FILE)) as fh:
        lk = json.load(fh)
    if lk.get("V") is None:
        print(f"{RULE_FILE}: no value; no m alpha^5 row (NOTES.md 6m)")
        return
    with open(os.path.join(HERE, "results_m6.json")) as fh:
        q1 = json.load(fh)["Q1 = <4 pi delta(r1)>"]
    with open(os.path.join(OUT, "eq_single_16_std.json")) as fh:
        r3 = json.load(fh)["values"]["1/r^3"]
    u_r3 = 2 * abs(R3_STEPS[-1]) + mp.mpf("1.6e-17")
    A, B, u_A, u_B, parts = form(lk["V"], lk["u"], q1["value"], q1["u"], r3, u_r3)
    nf = lambda x: mp.nstr(x, 12)  # noqa: E731
    out = {"A": nf(A), "u_A": nf(u_A), "B": nf(B), "u_B": nf(u_B),
           "inputs": {"rule": RULE_FILE, "lnk0": lk["V"], "u_lnk0": lk["u"], "Q1": q1["value"], "u_Q1": q1["u"], "r^-3": r3,
                      "u_r^-3": nf(u_r3), "lnk0_1s_Z1": nf(LNK0_1S_H)},
           "parts": {k: nf(v) for k, v in parts.items()},
           "how": "E5 = A + B ln(alpha^-2), m alpha^5, He(2³S) minus He⁺(1s), infinite mass (NOTES.md 6m); an estimate"}
    with open(os.path.join(OUT, "m5_row.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
