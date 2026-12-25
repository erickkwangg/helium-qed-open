"""W3c run 49: rule HE2P-E2's guard (e) at the node its text names, the top node of P2 (k ≈ 979), on one basis.

Rule HE2P-E2 (NOTES.md section 59) takes guard (e), |k P_L2 from certified solves - from the approximate ones| < 1e-30,
"at the top node of P2". he_el2p_rows.jobs flags the node with the last index of P2, and he_kgrid.nodes lists each
panel's nodes from the top down, so the stored (e) rows are at k ≈ 102.1, the lowest node of P2 (found in run 49, after
the rule's one application; NOTES.md section 62). This evaluates the guard at the top node, k ≈ 979.0 (index 0), with the
rule's own build and row code (he_el2p_rows.build and _row, unchanged), and checks that the approximate row there equals
the stored row digit for digit. It changes nothing in the rule's rows, value or u, and prints no row.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el2p_guard_e.py OMEGA LADDER
      (run 49 ran r2 at omega 5, 6 and 7; their lines are in he_el2p_guard_e_output.txt)
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2p  # noqa: E402
import he_el2p_rows as R  # noqa: E402


def main(omega, ladder):
    t0 = time.time()
    R.build(omega, ladder)
    t1 = time.time()
    (job,) = [(p, i, ks, "e") for p, i, ks, _ in he_el2p.grid() if p == "P2" and i == 0]
    out = R._row(job)
    d = json.load(open(os.path.join(he_el2p.OUT, f"{ladder}_w{omega}.json")))
    stored = {r["k"]: r for r in d["rows"]}[job[2]]
    same = stored["kP"] == out["kP"] and stored["kS"] == out["kS"]
    ok = abs(float(out["(e)"])) < float(he_el2p.GUARD_LIMITS["(e)"])
    print(f"{ladder}_w{omega}: guard (e) at the top node of P2 (k = {job[2][:12]}): {out['(e)']} (certified radius "
          f"{out['(e) radius']}) -> {ok}; the approximate row equals the stored one: {same}; build {t1 - t0:.0f} s, row "
          f"{out['seconds']} s", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
