"""Task W3c4's 25 commands, each on a small sample of its own set's bases, before the DGX Spark runs them (W3c run
134; NOTES.md section 151).

Every command that `he_el1p_rule.py commands` prints runs here through `he_el1p_rule.main`, the code path of the
command line, with three things replaced: each set's bases by a sample of them (`sample`: a sub-list of the set's own
basis, in its order, holding the first functions that `smoke` takes, functions spread over the whole list, and
functions spread over those that set C4's basis of the channel lacks, so that each set's own kinds of functions
enter), the sets' Phis by Phi(2), and the record folder by a temporary one. Then every record is loaded as `value`
loads it, every sum of the rule is composed and passed through `he_el1p_sum.check_inputs`, and `value` runs on these
records with zero constants, no D1 check and no gaps, as `fake` runs it.

It shows that each job runs to its end on its own set's kinds of functions and writes a record that the sum takes,
with the same fields as the full-size records made in the sandbox. It does not show the jobs' time or memory at full
size, nor anything about Phi(6) or Phi(7). Never a rule row: Phi(2), sampled bases, files under /tmp. It prints no
row value, no I1 and no guard value.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/w3c4_dryrun.py [WORKERS]
"""
import contextlib
import io
import json
import os
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_el1p_rule as H  # noqa: E402

OMEGA_DRY = 2
N_FRONT = dict(H.SMOKE_N)       # smoke's first functions: S 20, Pe 10, De 10 (the 2³S state needs the front of 3S)
N_SPREAD = 4                    # functions spread over the whole list
N_OWN = 6                       # functions spread over those C4's basis of the channel lacks


def _key(f):
    return repr(f)


def spread(items, m):
    """m items at evenly spaced places of the list (all of them if it is no longer than m)."""
    if len(items) <= m:
        return list(items)
    return [items[(i * len(items)) // m] for i in range(m)]


def sample(full, ref, front):
    """A sub-list of `full`, in its order: its first `front` functions, N_SPREAD spread over it, and N_OWN spread over
    those not in `ref`. Returns (the sub-list, how many of it are not in ref)."""
    ref_keys = {_key(f) for f in ref}
    own = [f for f in full if _key(f) not in ref_keys]
    chosen = {_key(f) for f in list(full[:front]) + spread(full, N_SPREAD) + spread(own, N_OWN)}
    out = [f for f in full if _key(f) in chosen]
    return out, sum(_key(f) not in ref_keys for f in out)


def samples(names=tuple(H.SETS)):
    """{set: {L: sampled basis}} and {set: {L: (sampled size, of it not in C4's, full size)}}."""
    c4 = H.bases("C4")
    out, info = {}, {}
    for n in names:
        b = H.bases(n)
        out[n], info[n] = {}, {}
        for L in H.CH:
            out[n][L], own = sample(b[L], c4[L], N_FRONT[L])
            info[n][L] = (len(out[n][L]), own, len(b[L]))
    return out, info


@contextlib.contextmanager
def patched(bases_of, out_dir, omega=OMEGA_DRY):
    """he_el1p_rule with the sampled bases, Phi(omega) for every set and records written to out_dir; restored after."""
    old_bases, old_out, old_sets = H.bases, H.OUT, dict(H.SETS)
    H.bases = lambda n: {L: list(v) for L, v in bases_of[n].items()}
    H.OUT = out_dir
    for n in H.SETS:
        H.SETS[n] = dict(H.SETS[n], phis=(omega,))
    try:
        yield
    finally:
        H.bases, H.OUT = old_bases, old_out
        H.SETS.clear()
        H.SETS.update(old_sets)


def argv_of(job, workers):
    n, part, L = job
    return ["ver", n, L, str(workers)] if part == "ver" else ["pwf", n, str(workers)]


def part_name(job):
    n, part, L = job
    return f"ver{L}" if part == "ver" else "pwf"


def header_of(part):
    import he_el1p_pwf_rows as PR
    import he_el1p_rows as R
    return PR.HEADER if part == "pwf" else R.HEADER


def run_jobs(jobs, bases_of, out_dir, workers=2):
    """Each job through he_el1p_rule.main with the sampled bases at Phi(2). Returns {job: report}; the drivers'
    printouts are kept out of stdout (their line count is reported). A job that fails is reported with its error, and
    the next job runs, so that one run lists every failing command."""
    import he_el1p_rows as R
    rep = {}
    with patched(bases_of, out_dir):
        for job in jobs:
            n, part, L = job
            buf, t0 = io.StringIO(), time.time()
            try:
                with contextlib.redirect_stdout(buf):
                    H.main(argv_of(job, workers))
                rec = H.load(n, part_name(job), OMEGA_DRY, out_dir=out_dir)
            except (Exception, SystemExit) as e:        # noqa: BLE001  (reported in the printout)
                rep[job] = {"seconds": round(time.time() - t0, 1), "error": f"{type(e).__name__}: {e}"}
                continue
            sec = time.time() - t0
            want = R.nodes(H.SETS[n]["panels"])
            rows = [(r["panel"], r["i"], r["k"]) for r in rec["rows"]]
            rep[job] = {"seconds": round(sec, 1), "lines printed": len(buf.getvalue().splitlines()),
                        "rows": len(rows), "on nodes": sorted(rows) == sorted(want),
                        "header fields": all(f in rec for f in header_of(part_name(job))),
                        "keys": (sorted(rec), sorted({k for r in rec["rows"] for k in r}))}
    return rep


def files_written(out_dir):
    return sorted(f for f in os.listdir(out_dir) if f.endswith(".json"))


def sums(out_dir):
    """Every sum value() composes, through records_of and he_el1p_sum.check_inputs: {key: True} (else the error)."""
    import he_el1p_sum as su
    get = (lambda m, part, om: H.load(m, part, OMEGA_DRY, out_dir=out_dir))      # noqa: E731
    keys = [("main", "M5", None), ("C4", "C4", None), ("Q4", "Q4", None), ("QL4", "QL4", None), ("X4", "X4", None)]
    keys += [(n, n, None) for n in H.STEEP_SETS]
    keys += [(H.MIXED[0], "C4", {"S": "X4"}), (H.MIXED[1], "M5", {"S": "X5S"})]
    out = {}
    for key, n, ver_from in keys:
        try:
            pwf, pver = H.records_of(n, OMEGA_DRY, get, ver_from)
            su.check_inputs(pwf, pver)
            out[key] = True
        except Exception as e:          # noqa: BLE001  (reported, not raised: the printout lists every sum)
            out[key] = f"{type(e).__name__}: {e}"
    return out


def value_runs(out_dir):
    """he_el1p_rule.value on the dry-run records, with zero constants, no D1 check, no gaps and P_L1(0) from M5's
    records, as `fake` passes them. Returns the number of sums it composed and the names of its u terms and guards."""
    import he_el1p_sum as su
    get = (lambda m, part, om: H.load(m, part, OMEGA_DRY, out_dir=out_dir))      # noqa: E731
    zero = {k: mp.mpf(0) for k in ("A1", "B1", "C1", "D1")}
    pwf, pver = H.records_of("M5", OMEGA_DRY, get)
    p0 = su.at_zero(pwf, pver, "B")["P_L1,N(0) <P^2>"]
    out = H.value(get, lambda om, pwf_, form="B", model="cusp", step=False: dict(zero),
                  lambda pwf_, pver_, c: (mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)),
                  gaps=lambda pver_: {L: mp.mpf(0) for L in H.CH}, p_l1_0=p0, show=False, synthetic=True)
    return len(out["I"]), sorted(out["u"]), sorted(out["guards"])


# full-size records made in the sandbox: (one written by a job, for the record's keys; one holding all 36 nodes, for
# the rows' keys: the merged P_pwf record keeps its panels' rows unchanged, and C4's 3Pe job was whole)
FULL_SIZE = {"pwf": ("C4_pwf_phi7_P0.json", "C4_pwf_phi7.json"),
             "verPe": ("C4_verPe_phi7.json", "C4_verPe_phi7.json")}


def full_size_keys(part):
    """(record keys, row keys) of the full-size records of this part made in the sandbox, or None when there is none
    (P_ver's 3S and 3De: all on the Spark). Key names only; no value is read."""
    if part not in FULL_SIZE or not all(os.path.exists(os.path.join(H.OUT, f)) for f in FULL_SIZE[part]):
        return None
    job, rows = (json.load(open(os.path.join(H.OUT, f), encoding="utf-8")) for f in FULL_SIZE[part])
    return sorted(job), sorted({k for r in rows["rows"] for k in r})


def verdict(n_jobs, ok_all, seconds):
    """The printout's last line. It ends in the verdict, as task W3c4's Do line reads it ("if its last line does not
    end in True, stop"); up to W3c run 142 it ended in the seconds, so it never ended in True (NOTES.md section 162)."""
    return f"all {n_jobs} commands ran and every sum composed ({round(seconds)} s in all): {ok_all}"


def main(argv):
    """The dry run; its lines are printed together at the end (W3c run 143), so that a run stopped before its end leaves
    no line at all, not a last line that ends in True (ten lines above the verdict end in True)."""
    workers = int(argv[0]) if argv else 2
    t0 = time.time()
    lines = []
    bases_of, info = samples()
    lines.append(f"W3c4 dry run (W3c run 134): every command of `he_el1p_rule.py commands` through he_el1p_rule.main "
                 f"on a sample of its set's own bases, Phi({OMEGA_DRY}), {workers} workers, records under /tmp. Never "
                 f"a rule row; no row value, I1 or guard value is printed.")
    lines.append(f"samples (sampled size, of it not in C4's basis of the channel, full size), built in "
                 f"{round(time.time() - t0)} s:")
    for n, d in info.items():
        lines.append(f"  {n}: " + ", ".join(f"{L} {s} ({own} not in C4's) of {full}"
                                            for L, (s, own, full) in d.items()))
    out_dir = tempfile.mkdtemp(prefix="w3c4_dryrun_")
    jobs = H.jobs()
    rep = run_jobs(jobs, bases_of, out_dir, workers)
    ok_all = True
    for job, r in rep.items():
        if "error" in r:
            ok_all = False
            lines.append(f"  {' '.join(argv_of(job, 'WORKERS'))}: PROBLEM after {r['seconds']} s: {r['error']}")
            continue
        pn = part_name(job)
        ref = full_size_keys(pn)
        same = None if ref is None else r["keys"] == ref
        ok = r["on nodes"] and r["header fields"] and same is not False
        ok_all &= ok
        keys = (f"record and row keys equal to those of {FULL_SIZE[pn][0]} and {FULL_SIZE[pn][1]}: {same}"
                if ref is not None else "no full-size record of this part made yet")
        lines.append(f"  {' '.join(argv_of(job, 'WORKERS'))}: {'ran' if ok else 'PROBLEM'} in {r['seconds']} s; "
                     f"{r['rows']} rows, on its panels' nodes once: {r['on nodes']}; header fields present: "
                     f"{r['header fields']}; {keys}; {r['lines printed']} driver lines")
    lines.append(f"files written: {len(files_written(out_dir))}: {' '.join(files_written(out_dir))}")
    s = sums(out_dir)
    for key, v in s.items():
        ok_all &= v is True
        lines.append(f"  sum {key}: records composed and check_inputs passed: {v}")
    try:
        n_sums, u_names, g_names = value_runs(out_dir)
        lines.append(f"value() ran on these records (zero constants; nothing of it printed): {n_sums} sums, u terms "
                     f"{', '.join(u_names)}; guards {', '.join(g_names)}")
    except Exception as e:              # noqa: BLE001
        ok_all = False
        lines.append(f"value() failed: {type(e).__name__}: {e}")
    lines.append(verdict(len(jobs), ok_all, time.time() - t0))
    print("\n".join(lines), flush=True)
    return ok_all


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
