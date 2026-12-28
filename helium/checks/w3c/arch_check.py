"""W3c run 144: the DGX Spark's aarch64 against this sandbox's x86-64, on the Spark jobs' own code and samples, before
the Spark's records are mixed with the sandbox's (NOTES.md section 163). Blind to the lead (section 0). Never a rule
row: samples of the sets' bases and the omega-2 state, records in a folder named on the command line. It prints no
value: booleans, counts, seconds, names of fields, and the size of a difference as a power of ten.

Why. Three of the Spark's tasks mix records made on the two machines, and each mix is guarded by exact comparisons of
strings that the code makes in exact rationals, python-flint's arb and mpmath:
  W3c4: set C4's 3Pe records and the P_pwf records of SM4, SC4, SP4, X4 and C4 were made here (x86-64); the rest is to
    be made on the Spark. he_el1p_sum.check_inputs refuses a sum unless the P_ver records' "E" and "<P^2>" agree and
    P_pwf's "A1 direct" P2 equals P_ver's "<P^2>" (spark_precheck.py compares Phi(6)'s and Phi(7)'s strings).
  W3c2: r2_w7's even P1 was made here; its P0,P2 is to be made on the Spark. w3c2_dryrun.py's `parts` compares the part
    files' header fields (E and N to 60 digits, the A3_N part, the poles) before `merge`, which does not.
  W3c3: its drows jobs merge a 3De entry into four records made here (w3c3_precheck.py compares the strings).
Section 151 left one thing open: whether the pinned wheels' aarch64 builds give the same digits. Each pre-check runs on
the Spark itself, first. This script lets the question be asked earlier, on this runner: run under qemu-user's
emulation of aarch64 (a container of the arm64 python:3.12 image with the pinned wheels for aarch64), it makes the same
jobs on the same samples as a run on x86-64, and `compare` checks every stored field of the two, then the mixes.

Modes (from the repository root):
  python helium/checks/w3c/arch_check.py run w3c4 OUT [WORKERS]
      set C4's four jobs (ver S, ver Pe, ver De, pwf) through he_el1p_rule.main on w3c4_dryrun's samples at Phi(2)
  python helium/checks/w3c/arch_check.py run w3c2 OUT [WORKERS]
      w3c2_dryrun.dry_run: every W3c2 job on its samples at omega 2 (eleven jobs), the five merges and the rule's last
      step
  python helium/checks/w3c/arch_check.py compare A B
      every JSON file in A and B, field by field (times skipped at every level: keys "seconds" and "seconds *"), then
      C4's sums with records of both folders through he_el1p_sum.check_inputs, and r2_w7's even part files (P1 from
      one folder, P0,P2 from the other) through w3c2_dryrun.parts_agree. Last line "...: True" if all is equal and
      every mix passes.
`run` writes OUT/machine.txt and OUT/printout.txt (the dry run's own lines, which hold no value).
"""
import json
import os
import platform
import re
import shutil
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

SKIP_KEYS = ("seconds",)                 # and every key that starts with "seconds " (P_ver's "seconds phi", ...)
C4_PARTS = ("verS", "verPe", "verDe", "pwf")
MIXES = ({"S": "B", "Pe": "A", "De": "B", "pwf": "A"},     # as W3c4 will mix C4: 3Pe and P_pwf here, 3S and 3De there
         {"S": "A", "Pe": "B", "De": "A", "pwf": "B"})


def machine():
    import flint
    import numpy
    return (f"machine {platform.machine()}, {platform.system()} {platform.release()}, Python "
            f"{platform.python_version()}, python-flint {flint.__version__} (FLINT {flint.__FLINT_VERSION__}), numpy "
            f"{numpy.__version__}, mpmath {mp.__version__} (backend {mp.libmp.BACKEND})")


def run(kind, out, workers=2):
    """Make the sample jobs of `kind` with records in `out`. Returns (lines, all ran)."""
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    if kind == "w3c4":
        import he_el1p_rule as H
        import w3c4_dryrun as D
        bases_of, info = D.samples(("C4",))
        jobs = [j for j in H.jobs() if j[0] == "C4"]
        rep = D.run_jobs(jobs, bases_of, out, workers)
        lines = [f"set C4's {len(jobs)} jobs on w3c4_dryrun's samples at Phi({D.OMEGA_DRY}), {workers} workers: "
                 + ", ".join(f"{L} {s} of {f}" for L, (s, _, f) in info["C4"].items())]
        ok = True
        for job, r in rep.items():
            good = "error" not in r and r["on nodes"] and r["header fields"]
            ok &= good
            lines.append(f"  {' '.join(D.argv_of(job, workers))}: " + (
                f"ran in {r['seconds']} s, {r['rows']} rows, on its nodes: {r['on nodes']}" if "error" not in r
                else f"PROBLEM after {r['seconds']} s: {r['error'][:300]}"))
    elif kind == "w3c2":
        import w3c2_dryrun as D
        lines = D.dry_run(workers, out_dir=out)
        ok = lines[-1].endswith("True")
    else:
        raise SystemExit(f"unknown kind {kind!r}")
    lines.append(f"{kind} on {platform.machine()}: {round(time.time() - t0)} s; all ran: {ok}")
    with open(os.path.join(out, "machine.txt"), "w", encoding="utf-8") as f:
        f.write(machine() + "\n")
    with open(os.path.join(out, "printout.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return lines, ok


def timing(key):
    """A key that holds a time: "seconds", or one that starts with "seconds " (he_el1p_rows' "seconds phi", ...)."""
    return key in SKIP_KEYS or key.startswith(tuple(k + " " for k in SKIP_KEYS))


def leaves(x, path=""):
    """(path, value) of every leaf of a JSON value; timing keys are skipped at every level."""
    if isinstance(x, dict):
        for k in sorted(x):
            if not timing(k):
                yield from leaves(x[k], f"{path}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from leaves(v, f"{path}[{i}]")
    else:
        yield path, x


def generic(path):
    """A path with its list indices replaced by [*], so that one field of every row is one name."""
    return re.sub(r"\[\d+\]", "[*]", path)


def rel_exponent(a, b):
    """floor(log10(|a - b| / max(|a|, |b|))) for two decimal strings or numbers, or None if either is not a number."""
    with mp.workdps(80):            # leaves mpmath's working precision as it was
        try:
            x, y = mp.mpf(str(a)), mp.mpf(str(b))
        except (ValueError, TypeError):
            return None
        if x == y:
            return None
        big = max(abs(x), abs(y))
        return int(mp.floor(mp.log10(abs(x - y) / big))) if big else None


def compare_files(pa, pb):
    """{'leaves': n, 'equal': n, 'only one side': n, 'differ': {generic path: count}, 'worst': exponent or None}."""
    la = dict(leaves(json.load(open(pa, encoding="utf-8"))))
    lb = dict(leaves(json.load(open(pb, encoding="utf-8"))))
    diff, worst = {}, None
    for p in set(la) & set(lb):
        if la[p] != lb[p]:
            g = generic(p)
            diff[g] = diff.get(g, 0) + 1
            e = rel_exponent(la[p], lb[p])
            if e is not None and (worst is None or e > worst):
                worst = e
    return {"leaves": len(set(la) | set(lb)), "equal": sum(la[p] == lb[p] for p in set(la) & set(lb)),
            "only one side": len(set(la) ^ set(lb)), "differ": diff, "worst": worst}


def c4_mixes(a, b):
    """C4's sum at Phi(2) through he_el1p_sum.check_inputs with each record from folder A or B as MIXES says.
    Returns [(mix label, passed, error name or '')]; None unless both folders hold C4's four records."""
    import he_el1p_rule as H
    import he_el1p_sum as S
    if not all(os.path.exists(os.path.join(d, f"C4_{p}_phi2.json")) for d in (a, b) for p in C4_PARTS):
        return None
    out = []
    for mix in MIXES:
        dirs = {"A": a, "B": b}
        pver = {L: H.load("C4", f"ver{L}", 2, out_dir=dirs[mix[L]]) for L in ("S", "Pe", "De")}
        pwf = H.load("C4", "pwf", 2, out_dir=dirs[mix["pwf"]])
        label = ", ".join(f"{k} from {v}" for k, v in mix.items())
        try:
            S.check_inputs(pwf, pver)
            out.append((label, True, ""))
        except Exception as e:      # noqa: BLE001  (its message may hold a value: only its type is reported)
            out.append((label, False, type(e).__name__))
    return out


def r2_w7_mixes(a, b):
    """r2_w7's even part files P1 from one folder and P0,P2 from the other, through w3c2_dryrun.parts_agree.
    Returns [(label, group counts, fields that differ)]; None if the folders hold no such files."""
    import w3c2_dryrun as D
    names = ("r2_w7_even_P1.json", "r2_w7_even_P0P2.json")
    if not all(os.path.exists(os.path.join(d, n)) for d in (a, b) for n in names):
        return None
    out = []
    for p1, p02 in (("A", "B"), ("B", "A")):
        dirs = {"A": a, "B": b}
        mixed = tempfile.mkdtemp(prefix="arch_check_r2_w7_")
        try:
            shutil.copy(os.path.join(dirs[p1], names[0]), mixed)
            shutil.copy(os.path.join(dirs[p02], names[1]), mixed)
            agree = D.parts_agree("r2_w7", mixed)
        finally:
            shutil.rmtree(mixed)
        out.append((f"P1 from {p1}, P0,P2 from {p02}", agree["even"][0], agree["even"][1]))
    return out


def compare(a, b):
    """The printout's lines and whether every file is equal and every mix passes."""
    fa = sorted(f for f in os.listdir(a) if f.endswith(".json"))
    fb = sorted(f for f in os.listdir(b) if f.endswith(".json"))
    lines = [f"arch_check.py compare (W3c run 144; NOTES.md section 163): records of the same sample jobs; no value "
             f"printed. A: {open(os.path.join(a, 'machine.txt'), encoding='utf-8').read().strip()}",
             f"B: {open(os.path.join(b, 'machine.txt'), encoding='utf-8').read().strip()}",
             f"files: {len(fa)} in A, {len(fb)} in B, {len(set(fa) & set(fb))} in both, names equal: {fa == fb}"]
    ok = fa == fb and bool(fa)
    total = equal = 0
    for f in sorted(set(fa) & set(fb)):
        r = compare_files(os.path.join(a, f), os.path.join(b, f))
        total, equal = total + r["leaves"], equal + r["equal"]
        same = r["equal"] == r["leaves"]
        ok &= same
        lines.append(f"  {f}: {r['leaves']} fields, equal {r['equal']}" + ("" if same else (
            f", on one side only {r['only one side']}, differ: "
            + ", ".join(f"{g} ({c})" for g, c in sorted(r["differ"].items()))
            + (f"; largest relative difference below 1e{r['worst'] + 1}" if r["worst"] is not None else ""))))
    lines.append(f"fields in all: {total}, equal {equal}")
    c4 = c4_mixes(a, b)
    if c4 is not None:
        for label, passed, err in c4:
            ok &= passed
            lines.append(f"  C4's sum at Phi(2), {label}: check_inputs passed: {passed}" + (f" ({err})" if err else ""))
    r2 = r2_w7_mixes(a, b)
    if r2 is not None:
        for label, count, diff in r2:
            ok &= not diff
            lines.append(f"  r2_w7's even part files, {label}: {count} files, header fields "
                         + ("equal" if not diff else "that differ: " + ", ".join(diff)))
    lines.append(f"every field equal on both machines and every mix accepted: {ok}")
    return lines, ok


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "run":
        out_lines, good = run(a[1], a[2], int(a[3]) if len(a) > 3 else 2)
    elif a and a[0] == "compare":
        out_lines, good = compare(a[1], a[2])
    else:
        raise SystemExit(__doc__)
    print("\n".join(out_lines), flush=True)
    sys.exit(0 if good else 1)
