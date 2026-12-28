"""Task W3c4's jobs left, from the names of the record files present (W3c run 130; NOTES.md section 147).

Rule HE2P-E1's rows are 25 jobs (he_el1p_rule.jobs(): P_ver one channel each, P_pwf all three channels). Each writes one
record per Phi of its set in helium/checks/w3c/he_el1p_rule_rows/, and some were made in the sandbox, whole or by panel,
so task W3c4's Do line lists exceptions by hand. This prints each job's state from the file names alone, and the
commands still to run, with each printout's file:

- done: every Phi of the set has a record that he_el1p_rule.load takes (the merged <SET>_<PART>_phi<omega>.json, or
  the file of a job run with the set's own panels when they are not P0, P1, P2: M5's _P0P1P2X);
- merge: the panel files cover the set's panels at a Phi whose record is missing, so only `merge` is left there;
- panels: some panel files exist, so only the missing panels are left, then `merge` for each Phi;
- todo: no file, so the whole command;
- check by hand: a file name it cannot read, a panel in two files, or Phis whose missing panels differ.

Under each job it also names the printouts its record files need (W3c4's Done when) that are not in helium/checks/w3c/.

It opens no record (only names), so it reads no row and no value, and it runs no job. The jobs' order is jobs()'s,
the main set first, as W3c4's Do line asks ("the four M5 jobs first").

Run:  python helium/checks/w3c/w3c4_left.py [WORKERS]    (states and commands; WORKERS stays a word if not given)
      python helium/checks/w3c/w3c4_left.py --check      (the same, then exit 1 unless all 25 jobs are done, each
                                                          with its printouts)
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import he_el1p_rule as rule  # noqa: E402

PRINTOUT = "helium/checks/w3c/he_el1p_rule_{tag}_output.txt"
MERGE = "python helium/checks/w3c/he_el1p_rule.py merge {n} {part} {om}"
PRECHECK = ("OMP_NUM_THREADS=1 python helium/checks/w3c/spark_precheck.py > "
            "helium/checks/w3c/spark_precheck_spark_output.txt")
DRYRUN = ("OMP_NUM_THREADS=1 python helium/checks/w3c/w3c4_dryrun.py 2 > "      # W3c run 134 (NOTES.md section 151)
          "helium/checks/w3c/w3c4_dryrun_spark_output.txt")
PANEL_RE = re.compile(r"^(?:P[0-2]|X)+$")


def part_of(part, L):
    """The part word of the record names and of `merge`: pwf, verS, verPe or verDe."""
    return "pwf" if part == "pwf" else f"ver{L}"


def panel_files(names, n, part, om):
    """{file name: [panels]} of the files <n>_<part>_phi<om>_<PANELS>.json in names, and [names it cannot read]."""
    pre = f"{n}_{part}_phi{om}_"
    got, bad = {}, []
    for f in sorted(names):
        if not (f.startswith(pre) and f.endswith(".json")):
            continue
        tail = f[len(pre):-len(".json")]
        if PANEL_RE.match(tail):
            got[f] = re.findall(r"P[0-2]|X", tail)
        else:
            bad.append(f)
    return got, bad


def state(n, part, names):
    """(state, panels left, Phis or notes) of one job from the file names in the record folder."""
    spec = rule.SETS[n]
    own, phis = list(spec["panels"]), spec["phis"]
    done = [om for om in phis if f"{n}_{part}_phi{om}.json" in names
            or f"{n}_{part}_phi{om}_{''.join(own)}.json" in names]          # he_el1p_rule.load's two names
    if len(done) == len(phis):
        return "done", [], []
    notes, left = [], {}
    if done:
        notes.append(f"the records of Phi {done} exist and those of Phi {[om for om in phis if om not in done]} do "
                     f"not, but one job makes every Phi of its set")
    for om in phis:
        if om in done:
            continue
        files, bad = panel_files(names, n, part, om)
        if bad:
            notes.append(f"Phi({om}): file names not read (merge would take them): {', '.join(bad)}")
        have = [q for ps in files.values() for q in ps]
        if len(set(have)) != len(have):
            notes.append(f"Phi({om}): a panel is in two files ({', '.join(files)})")
        if set(have) - set(own):
            notes.append(f"Phi({om}): panels {sorted(set(have) - set(own))} are not the set's {own}")
        left[om] = [q for q in own if q not in have]
    if len({tuple(v) for v in left.values()}) > 1:
        notes.append("the Phis lack different panels: " + "; ".join(f"Phi({om}) {v}" for om, v in left.items()))
    if notes:
        return "check by hand", [], notes
    miss = next(iter(left.values()))
    if not miss:
        return "merge", [], list(left)
    return ("todo" if miss == own else "panels"), miss, list(left)


def printouts_missing(n, part, names, outs):
    """The printouts of a job's record files that W3c4's Done when asks for and outs lacks: one per job run,
    he_el1p_rule_<SET>_<PART>_<PANELS>_output.txt for a panel job, he_el1p_rule_<SET>_<PART>_output.txt for a job run
    with the set's own panels (its records have no panel tail, or M5's _P0P1P2X)."""
    own, want = "".join(rule.SETS[n]["panels"]), set()
    for om in rule.SETS[n]["phis"]:
        files, _ = panel_files(names, n, part, om)
        for f in files:
            tail = f[len(f"{n}_{part}_phi{om}_"):-len(".json")]
            want.add(f"{n}_{part}" + ("" if tail == own else f"_{tail}"))
        if f"{n}_{part}_phi{om}.json" in names and not files:
            want.add(f"{n}_{part}")
    return sorted(f for f in (PRINTOUT.format(tag=t).split("/")[-1] for t in want) if f not in outs)


def report(out_dir=rule.OUT, workers="WORKERS", precheck=None, show=True, txt_dir=HERE):
    """[(set, part, state, commands, printouts missing)] for jobs(), and the lines printed."""
    names = set(os.listdir(out_dir)) if os.path.isdir(out_dir) else set()
    outs = set(os.listdir(txt_dir)) if os.path.isdir(txt_dir) else set()
    rows, lines = [], []
    for n, p, L in rule.jobs():
        part = part_of(p, L)
        st, miss, extra = state(n, part, names)
        cmd = rule.command(n, p, L, workers)
        if st == "todo":
            cmds = [f"{cmd} > {PRINTOUT.format(tag=f'{n}_{part}')}"]
        elif st == "panels":
            cmds = [f"{cmd} {','.join(miss)} > {PRINTOUT.format(tag=f'{n}_{part}_' + ''.join(miss))}"]
            cmds += [MERGE.format(n=n, part=part, om=om) for om in rule.SETS[n]["phis"]]
        elif st == "merge":
            cmds = [MERGE.format(n=n, part=part, om=om) for om in extra]
        else:
            cmds = []
        lost = printouts_missing(n, part, names, outs)
        rows.append((n, part, st, cmds, lost))
        lines.append(f"{n} {part}: {st}" + (f" (panels left {','.join(miss)})" if st == "panels" else ""))
        lines += [f"    note: {x}" for x in extra] if st == "check by hand" else []
        lines += [f"    printout missing: {f}" for f in lost]
        lines += [f"    {c}" for c in cmds]
    left = [r for r in rows if r[2] != "done"]
    head = [f"rule HE2P-E1's jobs (task W3c4): {len(rows)} in all, {len(rows) - len(left)} done, {len(left)} left, "
            f"{sum(bool(r[4]) for r in rows)} with a printout missing "
            f"(record folder {os.path.relpath(out_dir, os.path.join(HERE, '..', '..', '..'))}; file names only)"]
    if precheck is None:
        precheck = os.path.exists(os.path.join(HERE, "spark_precheck_spark_output.txt"))
    if left and not precheck:
        head.append(f"on the DGX Spark, first the pre-check, then the dry run (W3c4's Do line says what to remake if "
                    f"the pre-check's last line is not 'all equal: True', and to stop if the dry run's last line does "
                    f"not end in True):\n    {PRECHECK}\n    {DRYRUN}")
    lines = head + lines
    if show:
        print("\n".join(lines))
    return rows, lines


def main(argv):
    check = "--check" in argv
    rest = [a for a in argv if a != "--check"]
    rows, _ = report(workers=rest[0] if rest else "WORKERS")
    if check and any(r[2] != "done" or r[4] for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main(sys.argv[1:])
