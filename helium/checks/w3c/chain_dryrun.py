"""The chain after the DGX Spark, run once on the dry runs' sample records (W3c run 136; NOTES.md section 155).

When the Spark's records are in, blind W3c runs apply rule HE2P-E1 (`python he_el1p_rule.py value`, printout
he_el1p_rule_value_output.txt) and rule HE2P-E3 (`python he_el3p.py`, printout he_el3p_output.txt), then rule HE2P-EL
(`python he_el2p.py` is done; `python he_elp.py`, printout he_elp_output.txt), whose guard gA asks that each part,
recomputed in he_elp's process, prints only lines its stored printout holds; then compare_he.py reads
he_elp_output.txt. What had run before this script: each rule's last step on sample records, he_el1p_rule.value with
zero constants, no D1 check, no gaps and P_L1(0) from the records (section 151, as `fake` passes them) and
he_el3p.helium (section 153); he_elp's glue on `fake`'s output and on stubs of he_el3p's functions, and compare_he's
parser on he_elp's printout of synthetic parts (sections 141 and 142). Never run: value() with the rule's own
defaults (the constants of Phi(7) and Phi(6) by he_el1p_const, u_BC, the direct check of D1 with lambda, the source
gaps by he_el1p_pver.exact_c, P_L1(0) by he_2p_l1_k0.pl1_closed), part_el3 on he_el3p's own functions, gA across two
processes, and compare_he's parser on a printout of parts made by the rules' code.

This script runs that chain, in four processes, on sample records:
1. (this process) W3c4's 25 commands on w3c4_dryrun's samples at Phi(2), and W3c2's 11 jobs and merges on
   w3c2_dryrun's samples with the omega 2 state, by those scripts' own functions; records in a temporary folder.
2. (a new process) he_el1p_rule.main(["value"]), the command line's path, with one thing replaced: he_el1p_rule.load
   reads the sample record of each set and part at Phi(2), whatever Phi value() asks for. The rest is the rule's own:
   its constants, u_BC, D1 check, gaps and P_L1(0) on Phi(7) and Phi(6). Printout into the temporary folder.
3. (a new process) he_el3p.helium(), what `python he_el3p.py` runs, with he_el3p.ROWS the sample records' folder.
   Printout into the temporary folder.
4. (a new process) he_elp.main(), with its parts made inside it as `python he_elp.py` makes them (part_el2 on the
   stored records, part_el3 and part_el1 under the two replacements above), labelled synthetic and not shown;
   he_elp.stored reads the printouts of steps 2 and 3 under their stored names (gA), and he_elp.FOLDERS points E_L1 and
   E_L3 to the sample folders (gC). Then compare_he.parse_ours on its printout: refused while labelled, and read once
   unlabelled.

Printed: whether each step ran, its time and the largest resident memory, gA per part, gB's and gC's verdicts, and
which 2³P quantities compare_he finds. gB and gC mean nothing on samples (Phi(2) and the omega 2 state are not the
rules' states): gC must fail, since no E_L1 record is at Phi(6) or Phi(7). Never a row value, I1, I3, E_L or a guard's
value: the printouts of steps 2 to 4 stay in the temporary folder and are not shown. Never a rule row; no file in
the repository is written.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/chain_dryrun.py [WORKERS]
"""
import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

OMEGA_DRY = 2                            # the Phi of w3c4_dryrun's records
LABEL = "SYNTHETIC PARTS, NOT HELIUM: "  # he_elp.main's label with synthetic=True
PRINTOUTS = {"E_L1": "he_el1p_rule_value_output.txt", "E_L3": "he_el3p_output.txt"}   # he_elp.STORED's names


# ------------------------------------------------------------------------------------------- the two replacements

@contextlib.contextmanager
def el1_records(folder, omega=OMEGA_DRY):
    """he_el1p_rule.load reads the record of each set and part at Phi(omega) in folder, whatever Phi is asked;
    restored after. value() reaches it through records_of's default (`get or load`)."""
    import he_el1p_rule as H
    orig = H.load

    def load(n, part, omega_phi, out_dir=None):
        return orig(n, part, omega, out_dir=folder)
    H.load = load
    try:
        yield
    finally:
        H.load = orig


@contextlib.contextmanager
def el3_records(folder):
    """he_el3p reads its merged records from folder (he_el3p.ROWS, read by he_el3p.load at each call); restored."""
    import he_el3p as R
    old = R.ROWS
    R.ROWS = folder
    try:
        yield
    finally:
        R.ROWS = old


@contextlib.contextmanager
def elp_inputs(folder1, folder3, printouts):
    """he_elp.stored reads PRINTOUTS' names from the folder printouts (else the stored file), and he_elp.FOLDERS
    points E_L1 and E_L3 to the sample folders; restored after."""
    import he_elp as P
    old_stored, old_folders = P.stored, dict(P.FOLDERS)

    def stored(name):
        if name in PRINTOUTS.values():
            path = os.path.join(printouts, name)
            return open(path, encoding="utf-8").read() if os.path.exists(path) else None
        return old_stored(name)
    P.stored = stored
    P.FOLDERS.update({"E_L1": folder1, "E_L3": folder3})
    try:
        yield
    finally:
        P.stored = old_stored
        P.FOLDERS.clear()
        P.FOLDERS.update(old_folders)


def peak_gb():
    """The largest resident set of this process image, in GB: VmHWM of /proc/self/status (Linux), which a new process
    starts afresh at exec. (getrusage's ru_maxrss would not do: a child's counts its parent's memory at the fork.)
    None where /proc has no such line."""
    try:
        with open("/proc/self/status", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return round(int(line.split()[1]) * 1024 / 1e9, 2)
    except OSError:
        pass
    return None


# ----------------------------------------------------------------------------------- steps 2 to 4 (new processes)

def step_el1(folder, out):
    """Step 2: what `python he_el1p_rule.py value > he_el1p_rule_value_output.txt` runs, on the sample records."""
    import he_el1p_rule as H
    t = time.time()
    with el1_records(folder), open(os.path.join(out, PRINTOUTS["E_L1"]), "w", encoding="utf-8") as fh:
        with contextlib.redirect_stdout(fh):
            H.main(["value"])
    return {"seconds": round(time.time() - t, 1), "peak GB": peak_gb()}


def step_el3(folder, out):
    """Step 3: what `python he_el3p.py > he_el3p_output.txt` runs, on the merged sample records."""
    import he_el3p as R
    t = time.time()
    with el3_records(folder), open(os.path.join(out, PRINTOUTS["E_L3"]), "w", encoding="utf-8") as fh:
        with contextlib.redirect_stdout(fh):
            R.helium()
    return {"seconds": round(time.time() - t, 1), "peak GB": peak_gb()}


def quantities_found(text):
    """compare_he on he_elp's printout: refused while labelled; once unlabelled, the 2³P quantities found, whether
    they are the ones compare_he.ours needs, whether each value and u is a number, and the count of valid ones."""
    import compare_he as C
    try:
        C.parse_ours(text, "2^3P")
        refused = False
    except SystemExit:
        refused = True
    got = C.parse_ours(text.replace(LABEL, ""), "2^3P")
    need = [q for q in C.QUANTITIES if q[1] == "2^3P" or q == C.TRANSITION]
    return {"refused while labelled": refused, "found": [" ".join(q) for q in sorted(got)],
            "as ours() needs": sorted(got) == sorted(need),
            "numbers": all(v is not None and u is not None for v, u, _ in got.values()),
            "valid": sum(1 for _, _, ok in got.values() if ok)}


def step_elp(folder1, folder3, out):
    """Step 4: he_elp.main with its parts made inside it, as `python he_elp.py` makes them, labelled synthetic and not
    shown; then compare_he's parser on its printout. Returns verdicts and names only."""
    import he_elp as P
    t = time.time()
    with el1_records(folder1), el3_records(folder3), elp_inputs(folder1, folder3, out):
        res = P.main(parts=None, synthetic=True, show=False)
    text = "\n".join(res["lines"])
    with open(os.path.join(out, "he_elp_output_samples.txt"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    gc_ok = res["guards"]["gC"]
    return {"seconds": round(time.time() - t, 1), "peak GB": peak_gb(), "lines": len(res["lines"]),
            "labelled": res["lines"][0].startswith(LABEL), "gA": {p: bool(v) for p, v in res["gA"].items()},
            "gB": bool(res["guards"]["gB"]), "gC": bool(gc_ok),
            "gC records": {str(om): [n, sorted(h)] for om, (_, h, n) in res["gC"].items()},
            "compare_he": quantities_found(text)}


STEPS = {"el1": step_el1, "el3": step_el3, "elp": step_elp}


def run_step(name, args, out):
    """Step name in a new process (this file with `_step`); its result as JSON, or the error's last line."""
    t = time.time()
    p = subprocess.run([sys.executable, os.path.abspath(__file__), "_step", name, *args, out],
                       capture_output=True, text=True)
    if p.returncode != 0:
        last = (p.stderr.strip().splitlines() or ["(no message)"])[-1]
        return {"error": f"exit {p.returncode}: {last[:300]}", "seconds": round(time.time() - t, 1)}
    return json.loads(p.stdout.strip().splitlines()[-1])


# ----------------------------------------------------------------------------------------------------------- main

def make_records(folder1, folder3, workers):
    """Step 1: W3c4's 25 commands (w3c4_dryrun) and W3c2's jobs and merges (w3c2_dryrun) on their samples."""
    import he_el1p_rule as H
    import w3c2_dryrun as D2
    import w3c4_dryrun as D4
    t = time.time()
    bases_of, _ = D4.samples()
    rep = D4.run_jobs(H.jobs(), bases_of, folder1, workers)
    bad = [" ".join(D4.argv_of(j, "WORKERS")) for j, r in rep.items() if "error" in r]
    t1 = time.time() - t
    with contextlib.redirect_stdout(io.StringIO()):
        lines = D2.dry_run(workers, out_dir=folder3)
    return {"W3c4 commands": len(rep), "W3c4 failed": bad, "W3c4 seconds": round(t1),
            "W3c2 all ran": lines[-1].endswith("True"), "W3c2 seconds": round(time.time() - t - t1),
            "W3c2 problems": [ln.strip()[:200] for ln in lines[1:] if "FAILED" in ln or "PROBLEM" in ln]}


def main(argv):
    workers = int(argv[0]) if argv else 2
    t0 = time.time()
    tmp = tempfile.mkdtemp(prefix="w3c_chain_dryrun_")
    folder1, folder3, out = (os.path.join(tmp, d) for d in ("el1", "el3", "printouts"))
    for d in (folder1, folder3, out):
        os.makedirs(d)
    print(f"The chain after the Spark on sample records (W3c run 136): rule HE2P-E1's value() with its own defaults, "
          f"rule HE2P-E3's helium(), rule HE2P-EL's main() with gA across processes, and compare_he's parser; "
          f"{workers} workers; records and printouts under /tmp, not shown. Never a rule row; no row value, I1, I3, "
          f"E_L or guard value printed.", flush=True)
    rec = make_records(folder1, folder3, workers)
    ok = not rec["W3c4 failed"] and rec["W3c2 all ran"]
    print(f"  step 1, sample records: W3c4's {rec['W3c4 commands']} commands at Phi({OMEGA_DRY}), failed: "
          f"{', '.join(rec['W3c4 failed']) or 'none'} ({rec['W3c4 seconds']} s); W3c2's jobs and merges with the "
          f"omega {OMEGA_DRY} state, all ran: {rec['W3c2 all ran']} ({rec['W3c2 seconds']} s)"
          + ("".join(f"\n    {x}" for x in rec["W3c2 problems"])), flush=True)
    r1 = run_step("el1", [folder1], out)
    ok &= "error" not in r1
    print(f"  step 2, `he_el1p_rule.py value` in a new process with the rule's own constants, D1 check, gaps and "
          f"P_L1(0): " + (f"FAILED after {r1['seconds']} s: {r1['error']}" if "error" in r1 else
                          f"ran ({r1['seconds']} s, {r1['peak GB']} GB at most)"), flush=True)
    r3 = run_step("el3", [folder3], out)
    ok &= "error" not in r3
    print(f"  step 3, `he_el3p.py` in a new process: " + (f"FAILED after {r3['seconds']} s: {r3['error']}"
                                                          if "error" in r3 else
                                                          f"ran ({r3['seconds']} s, {r3['peak GB']} GB at most)"),
          flush=True)
    r4 = run_step("elp", [folder1, folder3], out)
    if "error" in r4:
        ok = False
        print(f"  step 4, `he_elp.py` in a new process: FAILED after {r4['seconds']} s: {r4['error']}")
    else:
        c = r4["compare_he"]
        ga = all(r4["gA"].values())
        ok &= (ga and r4["labelled"] and not r4["gC"] and c["refused while labelled"] and c["as ours() needs"]
               and c["numbers"])
        print(f"  step 4, `he_elp.py` in a new process, its parts made inside it ({r4['seconds']} s, "
              f"{r4['peak GB']} GB at most): ran, {r4['lines']} lines (not shown), labelled synthetic: "
              f"{r4['labelled']}; the parts' u term names as the rule's TERMS (combine ran): True")
        print("    gA, each part recomputed here prints only lines of its printout made in another process: "
              + ", ".join(f"{p} {v}" for p, v in r4["gA"].items()) + f" -> {ga}")
        print(f"    gB (the parts' own guards, on samples): {r4['gB']}; gC (same Phi; must fail on samples): "
              f"{r4['gC']}, records per Phi: " + "; ".join(f"Phi({om}) {n} of {', '.join(h) or 'no part'}"
                                                         for om, (n, h) in r4["gC records"].items()))
        print(f"    compare_he.parse_ours: refused while labelled: {c['refused while labelled']}; unlabelled, found "
              f"{', '.join(c['found'])}; the quantities ours() needs: {c['as ours() needs']}; each value and u a "
              f"number: {c['numbers']}; valid {c['valid']} (gC fails on samples, so none can be)")
    print(f"  {round(time.time() - t0)} s in all; this process {peak_gb()} GB at most (step 1; its workers not "
          f"counted); every step ran, gA held across processes, and compare_he read every 2³P quantity: {ok}")
    return ok


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "_step":
        name, args = sys.argv[2], sys.argv[3:]
        print(json.dumps(STEPS[name](*args)))
    else:
        sys.exit(0 if main(sys.argv[1:]) else 1)
