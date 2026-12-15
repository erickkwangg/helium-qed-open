#!/usr/bin/env python3
"""Task N1c (checker), part 4: compare the committed blind numbers with the claims, by script.

Run from the repository root, after n1c_numerics.json is committed:

    python helium/derivation/n1c/n1c_compare.py > helium/derivation/n1c/n1c_compare_output.txt

Reference values are taken only from the claim statements in CLAIMS.md (P-054(d), P-055(b)/(c),
P-056(a)/(b), and P-051(a)/(c), which P-054(d) says N1's class-T numbers agree with to 2e-15).
For each reference the script first checks that the quoted string occurs verbatim in that
claim's row of CLAIMS.md (a transcription check), then compares.

Rule (fixed before the comparison was run): agree if
    |mine - claim| <= half a unit of the claim's last printed digit + the claim's stated u + 2 u_mine,
with u_mine the internal variation printed in n1c_numerics_output.txt (quadrature step / grid /
response variant, or basis Omega 8 -> 10 for the correlated states). N1's own output files were not
read (blind rule of the task).
"""

import json
import pathlib
import subprocess
from decimal import Decimal

import mpmath as mp

mp.mp.dps = 30
ROOT = pathlib.Path(__file__).resolve().parents[3]
HERE = pathlib.Path(__file__).resolve().parent
NUM = json.loads((HERE / "n1c_numerics.json").read_text())
CLAIMS = (ROOT / "CLAIMS.md").read_text().splitlines()


def claim_row(cid):
    rows = [ln for ln in CLAIMS if ln.startswith(f"| {cid} |")]
    assert len(rows) == 1, cid
    return rows[0]


def to_dec(txt):
    """'−5.949 944 761' -> Decimal, and half a unit of the last printed digit."""
    t = txt.replace("−", "-").replace(" ", "").replace("+", "")
    d = Decimal(t)
    exp = d.as_tuple().exponent
    return d, Decimal(5) * Decimal(10) ** (exp - 1)


rows = []


def compare(label, cid, quoted, mine, u_claim=0.0, u_mine=0.0):
    present = quoted in claim_row(cid)
    ref, half = to_dec(quoted)
    mine = Decimal(str(mine))
    diff = mine - ref
    tol = half + Decimal(str(u_claim)) + 2 * Decimal(str(u_mine))
    ok = present and abs(diff) <= tol
    rows.append({"label": label, "claim": cid, "quoted": quoted, "quoted_found_in_claim": present,
                 "mine": str(mine), "diff": f"{float(diff):.2e}", "tol": f"{float(tol):.2e}", "agree": ok})


def main():
    num_commit = subprocess.run(["git", "log", "-1", "--format=%H %cI", "--",
                                 "helium/derivation/n1c/n1c_numerics.json"],
                                cwd=ROOT, capture_output=True, text=True).stdout.strip()
    T = NUM["T"]
    # ---- P-054(d): T(s) at s = 0.0823 (total and RV1's mechanism) ----
    compare("T_total(0.0823)", "P-054", "−5.949 944 761", T["0.0823"]["total"], 0, T["0.0823"]["var_total"])
    compare("T_classT(0.0823)", "P-054", "−5.134 805 684", T["0.0823"]["classT"], 0, T["0.0823"]["var_classT"])
    # ---- P-051(c): N3's class-T values (P-054(d): N1's T agrees with them to 2e-15 relative) ----
    for s, q in [("0.1", "−4.701 367 658"), ("0.3", "−2.663 807 458"), ("1", "−1.220 323 553"),
                 ("3", "−0.513 693 801"), ("10", "−0.173 897 137")]:
        compare(f"T_classT({s}) [N3 via P-054(d)]", "P-051", q, T[s]["classT"], 0, T[s]["var_classT"])
    # ---- P-055(b) and P-056(b): hydrogenic outer orbitals (u <= 3e-6 interpolation, P-055(a)) ----
    H = NUM["hydrogenic"]
    for orb, b6, rem in [("3d", "−0.866 02", "−1.9386"), ("2p", "−2.9648", "−3.2481"), ("2s", "−3.5805", "−3.0340")]:
        compare(f"{orb} total beyond a6", "P-055", b6, H[orb]["tot"]["beyond_a6"], 3e-6, H[orb]["tot"]["step_var"])
        compare(f"{orb} total remainder beyond a7", "P-055", rem, H[orb]["tot"]["remainder"], 3e-6,
                H[orb]["tot"]["step_var"])
    d = H["3d"]
    for key, q6, q7, qr in [("tot", "−0.866 02", "+1.072 62", "−1.938 65"),
                            ("T", "−0.736 25", "+1.081 43", "−1.817 68"),
                            ("CT_plus_SS", "−0.129 77", "−0.008 80", "−0.120 96")]:
        u_m = d["tot"]["step_var"] if key != "T" else d["T"]["step_var"]
        compare(f"3d {key} beyond a6", "P-056", q6, d[key]["beyond_a6"], 2e-6, u_m)
        compare(f"3d {key} a7 term", "P-056", q7, d[key]["a7"], 2e-6, u_m)
        compare(f"3d {key} remainder", "P-056", qr, d[key]["remainder"], 2e-6, u_m)
    # ---- P-051(c): N3's class-T remainders, hydrogenic (alpha CODATA 2018 there; effect < 1e-8) ----
    for orb, q in [("2s", "−2.849 527"), ("2p", "−3.050 918"), ("3d", "−1.817 681")]:
        compare(f"{orb} classT remainder [N3]", "P-051", q, H[orb]["T"]["remainder"], 0, H[orb]["T"]["step_var"])
    # ---- P-055(c): project wave functions, Omega = 10 ----
    S = NUM["states"]
    for name, b6, a7, rem, u in [("2^3S", "−3.564 06", "+0.0824", "−3.6465", 5e-6),
                                 ("2^3P", "−3.380 90", "+0.0217", "−3.4026", 1.5e-5)]:
        s10, s8 = S[name]["10"], S[name]["8"]
        u_basis = abs(float(s10["remainder"]) - float(s8["remainder"])) + float(s10["step_var_remainder"])
        compare(f"{name} beyond a6 (Omega 10)", "P-055", b6, s10["beyond_a6"], u, u_basis)
        compare(f"{name} a7 term (Omega 10)", "P-055", a7, s10["a7"], u, u_basis)
        compare(f"{name} remainder beyond a7 (Omega 10)", "P-055", rem, s10["remainder"], u, u_basis)
    # split of the remainder by region of r2 (n1c_split.py, Gauss-Legendre; u_mine = n 40 vs 60 spread)
    SP = json.loads((HERE / "n1c_split.json").read_text())
    for name, qs in [("2^3S", ("−0.405", "−1.793", "−1.449")), ("2^3P", ("−0.475", "−1.453", "−1.474"))]:
        for key, q in zip(("r2<2", "2-4", ">4"), qs):
            compare(f"{name} remainder from r2 {key}", "P-055", q, SP[name][key], 0, SP[name]["spread_n40_n60"])
    compare("2^3S share of remainder from r2 < 4", "P-055", "60", 100 * float(SP["2^3S"]["share_r2<4"]), 0, 0)
    compare("2^3P share of remainder from r2 < 4", "P-055", "57", 100 * float(SP["2^3P"]["share_r2<4"]), 0, 0)
    compare("2^3S remainder in MHz", "P-055", "−0.4965", S["2^3S"]["10"]["remainder_MHz"], 0, 1e-6)
    compare("2^3P remainder in MHz", "P-055", "−0.4633", S["2^3P"]["10"]["remainder_MHz"], 0, 3e-6)
    # ---- P-056(a): half-power coefficient (exact in the claim) and the 8/3 tail ----
    a_c = -848 * mp.sqrt(2) * mp.pi ** mp.mpf(1.5) / 231
    a_fit = mp.mpf(NUM["small_s"]["a_total"])
    rows.append({"label": "half-power coefficient a_c (total)", "claim": "P-056",
                 "quoted": "a_c = −(3π/4)(8/3)M_b(−11/2) = −848√2π^{3/2}/231",
                 "quoted_found_in_claim": "−848√2π^{3/2}/231" in claim_row("P-056"),
                 "mine": mp.nstr(a_fit, 10), "diff": mp.nstr(a_fit - a_c, 3),
                 "tol": "1e-4 (fit, see output)", "agree": bool(abs(a_fit - a_c) < 1e-4)})
    c_T = 16 * mp.pi ** mp.mpf(1.5) * (4 - 53 * mp.sqrt(2)) / 231
    a_fitT = mp.mpf(NUM["small_s"]["a_T"])
    rows.append({"label": "half-power coefficient, RV1's mechanism", "claim": "P-051",
                 "quoted": "c = 16π^{3/2}(4 − 53√2)/231",
                 "quoted_found_in_claim": "16π^{3/2}(4 − 53√2)/231" in claim_row("P-051"),
                 "mine": mp.nstr(a_fitT, 10), "diff": mp.nstr(a_fitT - c_T, 3),
                 "tol": "1e-4 (fit, see output)", "agree": bool(abs(a_fitT - c_T) < 1e-4)})
    t10, t12 = mp.mpf(NUM["tail"]["1e10"]), mp.mpf(NUM["tail"]["1e12"])
    tail = t12 + (t12 - t10) / 9          # Richardson for an eta^(-1/2) correction
    rows.append({"label": "xi^(-9/2) coefficient of the 1s response", "claim": "P-056",
                 "quoted": "8/3", "quoted_found_in_claim": "coefficient 8/3" in claim_row("P-056"),
                 "mine": mp.nstr(tail, 12), "diff": mp.nstr(tail - mp.mpf(8) / 3, 3), "tol": "3e-6 (claim)",
                 "agree": bool(abs(tail - mp.mpf(8) / 3) < 3e-6)})

    print("# N1c part 4: blind numbers (n1c_numerics.json) against the claim statements")
    print(f"n1c_numerics.json last committed in: {num_commit}")
    print("rule: |mine - claim| <= half unit of last printed digit + claim u + 2 u_mine; quoted string must"
          " occur in the claim row\n")
    print(f"{'quantity':42} {'claim':6} {'quoted':>16} {'mine':>20} {'diff':>10} {'tol':>9}  agree")
    for r in rows:
        print(f"{r['label']:42} {r['claim']:6} {r['quoted'][:16]:>16} {str(r['mine'])[:20]:>20} {r['diff']:>10}"
              f" {r['tol'][:9]:>9}  {'yes' if r['agree'] else 'NO'}{'' if r['quoted_found_in_claim'] else ' (quote not found!)'}")
    n_ok = sum(r["agree"] for r in rows)
    print(f"\n{n_ok} of {len(rows)} agree.")
    (HERE / "n1c_comparison.json").write_text(json.dumps({"numbers_commit": num_commit, "rows": rows,
                                                          "agree": n_ok, "total": len(rows)}, indent=1))


if __name__ == "__main__":
    main()
