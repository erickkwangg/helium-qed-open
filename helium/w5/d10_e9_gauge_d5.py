"""W5 stage D10, part 2b: E_9 in Coulomb gauge in d = 5, the dimension part 2 left out.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 29c2; 29f item 3, 30f item 3 and
39h item 3 list "E_9 in d = 5" as a cheap extra). Stage D6 part 1 (d6_e9_e11.py) derived E_9's
Feynman-gauge kernel with explicit Clifford matrices in d = 3, 4 and 5, and read off coefficients
a0, a1, a2, c that are the same in all three. Stage D10 part 2 (d10_e9_gauge.py) formed the same
exchange in Coulomb gauge and compared the two kernels in d = 3 and 4 only, because d = 5 was too
slow on the loaded runner. Its note says the same result is expected in d = 5, "an expectation,
not a check". This script runs that check in d = 5.

Rule (fixed before any d = 5 row exists): d10_e9_gauge.py's functions are used unchanged
(pieces, difference, analyse, check; d6's Clifford matrices, spinors and bilinears). The same
four prescriptions for the Coulomb line's q0^2, (a) q01^2, (b) q02^2, (c) q01 q02 and
(d) ((q01 + q02)/2)^2, and the same built-in checks as in d = 3 and 4, now with d = 5:
  - the difference has no eta^0 or eta^1 part, and at eta^2 it is spin-independent;
  - the Pauli-term current drops out (q.T = 0 identically);
  - the difference is -2 F1p (omega1 omega2 - q0^2)/|q|^2 (both diagrams, J^0 -> 1), with
    omega1 = P1.q and omega2 = P2.q in five components;
  - it vanishes on the energy shell (P1 - P2).q = 0;
  - for (c) it is 0 identically.
The negative control of part 2 (the Coulomb line's q0^2 term without the transverse
q_i q_j/|q|^2 term must not vanish on the shell) is run in d = 5 too (part 2 ran it in d = 3).
Each prescription and the control run in their own process (they are independent; each process
builds d = 5's spinors itself), only to save wall time.

What it adds: the Coulomb-gauge check of E_9's kernel then covers the same three dimensions as
D6's kernel. Internal: no printed coefficient is used or compared, and nothing is compared with
the paper. Exact (SymPy).

Output: helium/w5/d10_e9_gauge_d5.json and d10_e9_gauge_d5_output.txt (the output text carries
run times; the JSON does not).
Run:  python helium/w5/d10_e9_gauge_d5.py [--workers N]   (d = 5; several minutes per process)
"""

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import d10_e9_gauge as e9  # noqa: E402

D = 5
TASKS = ("c", "a", "b", "d", "neg")
ZERO = "0 identically (off the shell too)"


def run_one(d, task):
    """One prescription ('a' to 'd') or the negative control ('neg') in dimension d.

    Returns plain strings and booleans only, with the checks that ran: (task, result, checks, seconds).
    """
    sys.path.insert(0, str(HERE))
    e9.CHECKS.clear()
    t0 = time.time()
    if task == "neg":
        Dbad, v = e9.difference(d, "c", transverse=False)
        sb = sp.expand(Dbad[0, 0].coeff(e9.ETA, 2))
        P1, P2, q = v["P1"], v["P2"], v["q"]
        shell_sub = {P1[0]: P2[0] - sum((P1[k] - P2[k]) * q[k] for k in range(1, d)) / q[0]}
        bad_on_shell = sp.simplify(sb.subs(shell_sub)) == 0
        e9.check(f"d={d} negative control: the incomplete Coulomb gauge does not vanish on the shell",
                 not bad_on_shell)
        result = {"vanishes_on_shell": bool(bad_on_shell)}
    else:
        scal = e9.analyse(d, task)
        if scal == 0:
            desc = ZERO
        else:
            desc = f"{sp.factor(scal)} / |q|^2  (vanishes on the shell (P1 - P2).q = 0)"
        result = {"desc": desc, "zero": bool(scal == 0)}
    return task, result, [[nm, bool(ok)] for nm, ok in e9.CHECKS], time.time() - t0


def main(outdir=HERE, workers=len(TASKS)):
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x, flush=True)
        lines.append(x)

    out("W5 stage D10 part 2b: E_9 (the Feynman-gauge row of E_SE's high-energy part) in Coulomb gauge, d = 5")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("Internal: compares our Coulomb-gauge kernel with our own Feynman-gauge kernel (d6_e9_e11.py),")
    out("with d10_e9_gauge.py's functions unchanged. No printed coefficient is used or compared.")
    out("")
    results, checks, secs = {}, {}, {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(run_one, D, t) for t in TASKS]
        for f in futs:
            task, res, chk, s = f.result()
            results[task], checks[task], secs[task] = res, chk, s
            out(f"   [{task} done after {time.time() - t0:.0f} s; {len(chk)} checks]")
    out("")
    rows = {}
    for pres in ("a", "b", "c", "d"):
        rows[pres] = results[pres]["desc"]
        out(f"d = {D}, ({pres}): Coulomb - Feynman = {rows[pres]}   ({secs[pres]:.0f} s)")
    all_checks = [c for t in TASKS for c in checks[t]]
    ok_all = all(ok for _, ok in all_checks)

    # the d = 3 and 4 rows of part 2, as committed, and the same statement in d = 5
    stored = json.loads((HERE / "d10_e9_gauge.json").read_text())
    srows = stored["coulomb_minus_feynman_times_q2_at_eta2"]
    c_zero_d5 = rows["c"] == ZERO
    c_zero_345 = c_zero_d5 and all(srows[str(d)]["c"] == ZERO for d in (3, 4)) and stored["dimensions"] == [3, 4]
    others_shell = all(("F1p" in rows[p]) and ("vanishes on the shell" in rows[p])
                       and ("F1pp" not in rows[p]) and ("F2p" not in rows[p]) for p in ("a", "b", "d"))
    all_checks.append(["d=5: prescription (c) gives 0 identically", c_zero_d5])
    all_checks.append(["d=5: (a), (b), (d) carry F1p only and vanish on the shell", others_shell])
    all_checks.append(["prescription (c) gives 0 identically in d = 3, 4 (part 2, committed) and 5", c_zero_345])
    ok_all = ok_all and c_zero_d5 and others_shell and c_zero_345
    out("")
    out(f"prescription (c) gives 0 identically in d = 3, 4 (d10_e9_gauge.json) and 5 (here): {c_zero_345}")
    out("So with q0^2 = q01 q02 the Coulomb-gauge E_9 kernel equals d6's Feynman-gauge kernel identically")
    out("in all three dimensions of d6's kernel; d6's a0, a1, a2, c, and H_9, are unchanged. With (a), (b),")
    out("(d) the two differ by -2 F1p x (off-shellness) x (nonlocal)/|q|^2, which vanishes on the shell.")
    out("")
    neg = results["neg"]["vanishes_on_shell"]
    out("Negative control, d = 5: the Coulomb line's q0^2 term without the transverse q_i q_j/|q|^2 term:")
    out(f"   vanishes on the shell: {neg} (expected False) -> [{'pass' if not neg else 'FAIL'}]   ({secs['neg']:.0f} s)")
    out("")
    nfail = sum(1 for _, ok in all_checks if not ok)
    out(f"checks: {len(all_checks) - nfail} passed, {nfail} failed")
    out(f"runtime {time.time() - t0:.1f} s (wall), {sum(secs.values()):.0f} s summed over {len(TASKS)} processes")
    res = {
        "stage": "W5 D10 part 2b: E_9 in Coulomb gauge against d6_e9_e11.py's Feynman gauge, d = 5",
        "rule": "d10_e9_gauge.py's functions unchanged; its four prescriptions, checks and negative control in d = 5",
        "prescriptions": stored["prescriptions"],
        "coulomb_minus_feynman_times_q2_at_eta2": {str(D): rows},
        "dimensions": [D],
        "c_zero_in_d5": bool(c_zero_d5),
        "c_zero_in_d3_d4_d5": bool(c_zero_345),
        "negative_control_d5_vanishes_on_shell": bool(neg),
        "checks": all_checks,
        "all_checks_pass": bool(ok_all),
        "notes": ("Exact. Kernels / e^2, both diagrams, through second order in the momenta, d = 5 (Euclidean "
                  "Clifford matrices 4 x 4, Dirac matrices 8 x 8, as in d6). Internal: no printed value used. "
                  "With prescription (c) the Coulomb-gauge E_9 kernel equals the Feynman-gauge one identically; "
                  "otherwise they differ off the energy shell only. Together with d10_e9_gauge.json (d = 3, 4)."),
    }
    outdir = Path(outdir)
    (outdir / "d10_e9_gauge_d5.json").write_text(json.dumps(res, indent=2) + "\n")
    (outdir / "d10_e9_gauge_d5_output.txt").write_text("\n".join(lines) + "\n")
    if not ok_all:
        raise SystemExit("some checks failed")
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=len(TASKS))
    ap.add_argument("--outdir", default=str(HERE))
    a = ap.parse_args()
    main(outdir=a.outdir, workers=a.workers)
