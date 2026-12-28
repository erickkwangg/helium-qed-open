"""W3c run 126: the DGX Spark's arithmetic against the sandbox's, for rule HE2P-E1's set C4, before task W3c4's jobs
(NOTES.md section 143). Blind to the lead (section 0). It reads no row and forms no number of E_L1.

Why. Rule HE2P-E1 (section 140) sums, per set and Phi, one P_pwf record and three P_ver records (3S, 3Pe, 3De).
he_el1p_sum.check_inputs refuses that sum unless the three P_ver records' "E" and "<P^2>" strings are equal, and P_pwf's
"A1 direct" P2 equals P_ver's "<P^2>". Set C4's 3Pe records (the job `ver C4 Pe`, W3c run 124) were made in the GitHub
Actions sandbox (x86-64). Its 3S, 3De and P_pwf records are to be made on the DGX Spark (aarch64). Those strings depend
on Phi alone: exact rational matrices, then inverse iteration in python-flint arb at 320 bits (states.solve_state), and
<P^2> in arb, printed to 20 and 16 digits. So the pinned libraries should print the same strings on any machine. This
script checks that on the machine it runs on.

What. In the job's order (he_el1p_rule.run_ver: the set's bases, which install the ladders; he_el1p_rows.build: Phi by
he_el1p_pver.phi), Phi(6) and Phi(7). For each, the three header fields that he_el1p_rows.header writes from Phi alone
("E" to 20 digits, "<H_B>" and "<P^2>" to 16), against those stored in he_el1p_rule_rows/C4_verPe_phi6.json and
_phi7.json. The channel build is skipped: he_el1p_pver.phi sets mpmath's and flint's precision itself, and the fields
do not depend on the channel (tests/test_w3c_spark_precheck.py checks phi_fields against he_el1p_rows.header on a tiny
channel).

Run, from the repository root (about a minute here):
    OMP_NUM_THREADS=1 python helium/checks/w3c/spark_precheck.py > helium/checks/w3c/spark_precheck_HOST_output.txt
with HOST `sandbox` or `spark`. The last line is "all equal: True" (exit status 0) if every string matches; then C4's
records may come from both machines. If not (exit status 1), make `ver C4 Pe` again on the machine that makes C4's
other records, so that all four come from one machine, and say so in the journal.
"""
import os
import platform
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

FIELDS = ("E", "<H_B>", "<P^2>")
SET, PART, PHIS = "C4", "verPe", (6, 7)


def phi_fields(ph):
    """The header fields he_el1p_rows.header writes from Phi alone, in its formats."""
    return {"E": mp.nstr(ph["E"], 20), "<H_B>": mp.nstr(ph["<H_B>"], 16), "<P^2>": mp.nstr(ph["<P^2>"], 16)}


def stored(omega_phi, n=SET, part=PART):
    """The stored record's three fields and its made_by line (he_el1p_rule.load; no row is read)."""
    import he_el1p_rule as rule
    rec = rule.load(n, part, omega_phi)
    return {f: rec[f] for f in FIELDS}, rec["made_by"]


def machine():
    return (f"machine {platform.machine()}, {platform.system()} {platform.release()}, Python "
            f"{platform.python_version()}, python-flint {flint.__version__}, mpmath {mp.__version__} "
            f"(backend {mp.libmp.BACKEND})")


def check(phis=PHIS, n=SET, part=PART, phi=None):
    """[(omega_Phi, {field: (mine, stored, equal)})], all equal, printed lines. phi: omega_Phi -> Phi's data (default
    he_el1p_pver.phi, called after the set's bases as in the job; the tests pass Phi made so)."""
    import he_el1p_pver as P
    import he_el1p_rule as rule
    t0 = time.time()
    if phi is None:
        rule.bases(n)                   # as he_el1p_rule.run_ver does before its build (installs the ladders)
        phi = P.phi
    lines = ["spark_precheck.py (W3c run 126; NOTES.md section 143): Phi's header fields of rule HE2P-E1's records, "
             f"remade here, against the stored {n}_{part} records. No row read.", machine()]
    res, ok = [], True
    for om in phis:
        t = time.time()
        mine = phi_fields(phi(om))
        ref, made = stored(om, n, part)
        cmp_ = {f: (mine[f], ref[f], mine[f] == ref[f]) for f in FIELDS}
        ok = ok and all(e for _, _, e in cmp_.values())
        res.append((om, cmp_))
        lines.append(f"Phi({om}) ({round(time.time() - t, 1)} s), against the record made by: {made}")
        for f, (a, b, e) in cmp_.items():
            lines.append(f"  {f}: equal {e}" + ("" if e else f" (here {a}, stored {b})"))
    lines.append(f"seconds in all: {round(time.time() - t0, 1)}")
    lines.append(f"all equal: {ok}")
    return res, ok, lines


if __name__ == "__main__":
    _, ok, out = check()
    print("\n".join(out))
    sys.exit(0 if ok else 1)
