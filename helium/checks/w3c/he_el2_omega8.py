"""W3c run 15: a diagnostic of rule HE-E2's u_omega, made after the rule's one application (NOTES.md section 25).

NOT PART OF THE RULE. The rule's value and u stand as he_el2.py printed them (he_el2_output.txt); a change to them
would be a deviation. This adds the `half` ladder at omega_psi = 8 (rows by he_el2_rows.py, same grid, same
estimator, psi's own constants at omega_psi 8) and prints the next omega step, Delta_8 = I2[half, 8] - I2[half, 7],
next to the rule's Delta_6, Delta_7 and u_omega = 2|Delta_7|. Everything printed is an estimate.

Run:  python helium/checks/w3c/he_el2_omega8.py      (needs he_el2_rows/half_w5 ... half_w8.json)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2  # noqa: E402


def main():
    mp.mp.dps = 40
    data = {om: he_el2.load(f"half_w{om}") for om in (5, 6, 7, 8)}
    consts = {om: he_el2.psi_constants(om) for om in (5, 6, 7, 8)}
    mp.mp.dps = 40
    res = {om: he_el2.estimate(data[om][1], consts[om]) for om in (5, 6, 7, 8)}
    I = {om: res[om]["I2"] for om in res}
    pref = 4 / (3 * mp.pi)
    print("diagnostic, not rule HE-E2: the half ladder at omega_psi 5 to 8 (estimates; I2 in the units of the k integral)")
    for om in (5, 6, 7, 8):
        d, _, rad = data[om]
        g1 = abs(mp.mpf(d["P_N(0)"][0]) - mp.mpf(d["P0_exact"]))
        r = res[om]
        print(f"  omega_psi {om}: N {d['N']}  Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  T {mp.nstr(r['T'], 8)}  "
              f"I2 {mp.nstr(r['I2'], 12)}  (fit rms {mp.nstr(r['rms'], 3)}; g1 {mp.nstr(g1, 2)}; largest radius {rad:.1e})")
    steps = {om: I[om] - I[om - 1] for om in (6, 7, 8)}
    print("  steps in I2: " + ", ".join(f"Delta_{om} {mp.nstr(v, 6)}" for om, v in steps.items())
          + f";  ratios Delta_7/Delta_6 {mp.nstr(steps[7] / steps[6], 3)}, Delta_8/Delta_7 {mp.nstr(steps[8] / steps[7], 3)}")
    u_om = 2 * abs(steps[7])
    print(f"  rule HE-E2's u_omega = 2|Delta_7| = {mp.nstr(u_om, 4)} in I2; |Delta_8| = {mp.nstr(abs(steps[8]), 4)} "
          f"({'inside' if abs(steps[8]) <= u_om else 'OUTSIDE'} it)")
    print(f"  the rule's omega correction I2[7] - I2[5] = {mp.nstr(I[7] - I[5], 8)}; with omega 8, I2[8] - I2[5] = "
          f"{mp.nstr(I[8] - I[5], 8)} (in E_L2 the difference is {mp.nstr(pref * steps[8], 4)})")


if __name__ == "__main__":
    main()
