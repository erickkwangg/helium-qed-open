"""Task W3c3's five jobs, each on a small sample of its own ³Dᵉ basis, before the DGX Spark runs them (W3c run 137;
NOTES.md section 156). Blind to the lead (section 0). Never a rule row; it prints no row value.

W3c3's Do line asks for `he_2p_ver_pe_tail.py build_de r2xa 4 WORKERS set:5,3/5@4+set:5,2@4+set:5/4,2@4+set:5/2,2@4`
(record "De 4 r2xa <that variant> G12" in he_2p_ver_pe_tail_rows.json, rows at 52 nodes) and, for LADDER r2x, r2xa,
r2xlo and halfx, `he_2p_ver_pe.py drows 4 LADDER WORKERS` (a "De" entry merged into the record "4 LADDER" of
he_2p_ver_lnk_rows.json, made in the sandbox; he_2p_ver_pe.store_merged asserts equal k nodes and equal "E" and "<P^2>"
strings, only after the build and the rows). Sections 153 and 154 left these commands untried. Here each runs through
its command line's own main(), at omega 4 with Phi(4) itself (seconds: section 154's pre-check makes it), with two
things replaced:
  - the job's ³Dᵉ basis by a sample of it (`sample`: a sub-list in its order: its first N_FRONT functions, N_SPREAD
    spread over the whole list, its last N_LAST, and N_OWN spread over those the reference basis lacks). For the drows
    jobs the reference is r2x's ³Dᵉ basis, so each ladder's own steep functions enter; for build_de it is r2xa's, so
    the four added sets' functions enter. The drows jobs' basis comes from he_2p_channels.chan_for (its "De" entry is
    sampled), build_de's from he_2p_ver_pe_tail.de_basis (sampled), each patched for one job and put back after it;
  - the two record files by copies in a temporary folder (he_2p_ver_lnk.OUT and he_2p_ver_pe_tail.OUT, put back after).
Then it checks the copies: build_de's record under the key W3c3's Done when names, with 52 rows each holding "De" and
nothing else of the file changed; each "4 LADDER" record with its "De" entries filled and all else as stored; every
other record unchanged; and each record's ³Dᵉ size equal to its job's sample's (so the sample was what the job built).
Then the readers W3c3's notes name for the next step, `he_2p_ver_pe.py band 4 PART FULL r2x De` and `he_2p_ver_lnk.py
fit 4 LADDER`, on the copies.

Printed: per job whether it ran, its seconds and the sampled basis's size (of it not in the reference; the full size),
the checks' verdicts (True or False), whether each reader ran, and the line counts of the captured printouts. The jobs'
and readers' printouts (row values) stay in the temporary folder and are never shown; an error is reported by its type
and the first 200 characters of its message. It shows that the commands run to their end at omega 4 on their own kinds
of ³Dᵉ functions and that their records merge and are read; not their time or memory at full size.

Run, from the repository root (a few minutes):
    OMP_NUM_THREADS=1 python helium/checks/w3c/w3c3_dryrun.py [WORKERS] > helium/checks/w3c/w3c3_dryrun_HOST_output.txt
with HOST `sandbox` or `spark`. The last line ends in "True" (exit status 0) if every job and reader ran and every
check passed, else in "False" (exit status 1).
"""
import contextlib
import copy
import json
import os
import platform
import shutil
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_ver_lnk as vl  # noqa: E402  (imports he_2p_verk, which sets the paths)
import he_2p_channels as C  # noqa: E402
import he_2p_pwf as pw  # noqa: E402
import he_2p_ver_pe as vpe  # noqa: E402
import he_2p_ver_pe_tail as tail  # noqa: E402
import he_2p_ver_pe_v as vpv  # noqa: E402  (its ORIGINAL is chan_for as imported, before any patch here)

OUTS = (vl.OUT, tail.OUT)                            # the repository's record files, put back after the dry run

OMEGA = 4
LADDERS = ("r2x", "r2xa", "r2xlo", "halfx")          # W3c3's drows jobs, in its order
VARIANT = "set:5,3/5@4+set:5,2@4+set:5/4,2@4+set:5/2,2@4"
TAIL_KEY = f"De {OMEGA} r2xa {VARIANT} G12"           # the record W3c3's Done when names
N_FRONT, N_SPREAD, N_LAST, N_OWN = 10, 4, 2, 6
# the readers W3c3's notes name: band OMEGA PART FULL BASE L, and fit OMEGA LADDER
READERS = tuple(("band", vpe.main, ["band", str(OMEGA), part, full, "r2x", "De"])
                for part, full in (("r2xa", "halfx"), ("r2xlo", "halfx"), ("r2xa", "r2xlo"))) + \
    tuple(("fit", vl.main, ["fit", str(OMEGA), lad]) for lad in LADDERS)


def _key(f):
    return repr(f)


def spread(items, m):
    """m items at evenly spaced places of the list (all of them if it is no longer than m)."""
    if len(items) <= m:
        return list(items)
    return [items[(i * len(items)) // m] for i in range(m)]


def sample(full, ref):
    """A sub-list of `full`, in its order: its first N_FRONT items, N_SPREAD spread over it, its last N_LAST, and N_OWN
    spread over those not in `ref`. Returns (the sub-list, how many of it are not in ref)."""
    ref_keys = {_key(f) for f in ref}
    own = [f for f in full if _key(f) not in ref_keys]
    parts = list(full[:N_FRONT]) + spread(full, N_SPREAD) + list(full[-N_LAST:]) + spread(own, N_OWN)
    chosen = {_key(f) for f in parts}
    out = [f for f in full if _key(f) in chosen]
    return out, sum(_key(f) not in ref_keys for f in out)


def drows_basis(ladder):
    """The ³Dᵉ basis of `drows OMEGA LADDER`, as he_2p_verk.channel_data asks chan_for for it (extra 0, others None)."""
    vpe.install()
    return list(vpv.ORIGINAL(OMEGA, vl.vk.ver.SETS, 0, steep=pw.LADDERS[ladder])["De"])


def build_de_basis(ladder="r2xa", variant=VARIANT, de_basis=None):
    """The ³Dᵉ basis of `build_de LADDER OMEGA WORKERS VARIANT`: he_2p_ver_pe_tail.de_basis as OnlyDe calls it."""
    vpe.install()
    extra, adds = vpv.parse(variant)
    return list((de_basis or tail.de_basis)(OMEGA, vl.vk.ver.SETS, extra, pw.LADDERS[ladder], adds))


@contextlib.contextmanager
def sampled(ref_drows, ref_build, info):
    """Within the block he_2p_channels.chan_for's "De" entry and he_2p_ver_pe_tail.de_basis are samples (`sample`, of
    r2x's and r2xa's bases); both are put back afterwards, also on an error. info[(path, steep)] = (sampled size, of it
    not in the reference, full size). OnlyDe (build_de) sets chan_for to its own function and, on leaving, to
    vpv.ORIGINAL; so use one block per job."""
    orig_chan, orig_de = C.chan_for, tail.de_basis

    def chan_for_s(*args, **kw):
        ch = dict(orig_chan(*args, **kw))
        full = list(ch["De"])
        ch["De"], own = sample(full, ref_drows)
        info[("drows", tuple(kw.get("steep", ())))] = (len(ch["De"]), own, len(full))
        return ch

    def de_basis_s(*args, **kw):
        full = list(orig_de(*args, **kw))
        out, own = sample(full, ref_build)
        info[("build_de", tuple(args[3]) if len(args) > 3 else tuple(kw.get("steep", ())))] = (len(out), own, len(full))
        return out

    C.chan_for, tail.de_basis = chan_for_s, de_basis_s
    try:
        yield info
    finally:
        C.chan_for, tail.de_basis = orig_chan, orig_de


@contextlib.contextmanager
def record_copies(folder):
    """he_2p_ver_lnk.OUT and he_2p_ver_pe_tail.OUT point to copies in `folder` within the block (put back after, also
    on an error). Yields (the lnk copy, the tail copy)."""
    old = (vl.OUT, tail.OUT)
    lnk, tl = os.path.join(folder, os.path.basename(vl.OUT)), os.path.join(folder, os.path.basename(tail.OUT))
    shutil.copyfile(vl.OUT, lnk)
    shutil.copyfile(tail.OUT, tl)
    vl.OUT, tail.OUT = lnk, tl
    try:
        yield lnk, tl
    finally:
        vl.OUT, tail.OUT = old


def peak_gb():
    """VmHWM of this process (Linux), in GB; None elsewhere. The forked workers are not counted."""
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return round(int(line.split()[1]) / 1024 ** 2, 2)
    except OSError:
        pass
    return None


def run(fn, argv, log):
    """fn(argv) with stdout and stderr captured into the file `log`. Returns (ran, seconds, error or "")."""
    t = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        try:
            with contextlib.redirect_stdout(fh), contextlib.redirect_stderr(fh):
                fn(argv)
            ok, err = True, ""
        except BaseException as e:      # SystemExit and AssertionError (store_merged's checks) included
            ok, err = False, f"{type(e).__name__}: {str(e)[:200]}"
    return ok, round(time.time() - t, 1), err


def lines_of(path):
    with open(path, encoding="utf-8") as fh:
        return sum(1 for _ in fh)


def check_lnk(before, after, ladders=LADDERS, omega=OMEGA, L="De", sizes=None):
    """{name: True/False} for the lnk copy: each "OMEGA LADDER" record has its L entries (sizes, c_L, a_L, every row,
    "seconds L") and, with them taken out, equals the stored record; no other record changed, none added or lost.
    sizes {ladder: n}, if given: the record's sizes[L] must be n (the job's sampled basis)."""
    out = {"same record keys": sorted(before) == sorted(after)}
    for lad in ladders:
        key = f"{omega} {lad}"
        if key not in after or key not in before:
            out[f"{key}: present"] = False
            continue
        a = copy.deepcopy(after[key])
        filled = (all(isinstance(a.get(n), dict) and L in a[n] for n in ("sizes", "c_L", "a_L"))
                  and all(L in e for e in a.get("rows", [])) and f"seconds {L}" in a)
        new = not any(L in before[key].get(n, {}) for n in ("sizes", "c_L", "a_L"))
        for n in ("sizes", "c_L", "a_L"):
            if isinstance(a.get(n), dict):
                a[n].pop(L, None)
        for e in a.get("rows", []):
            e.pop(L, None)
        a.pop(f"seconds {L}", None)
        out[f"{key}: {L} filled"] = filled
        if sizes is not None:
            out[f"{key}: {L} size the sample's"] = filled and after[key]["sizes"][L] == sizes.get(lad)
        out[f"{key}: had no {L} before"] = new
        out[f"{key}: all else as stored"] = a == before[key]
    others = [k for k in before if k not in {f"{omega} {lad}" for lad in ladders}]
    out["other records unchanged"] = all(after.get(k) == before[k] for k in others)
    return out


def check_tail(before, after, key=TAIL_KEY, n_rows=52, L="De", size=None):
    """{name: True/False} for the tail copy: the record `key` is new, has n_rows rows each holding L, its "chan" is L
    and its "grid" "KS+G12" (and, if size is given, its sizes[L] is size, the job's sampled basis); every other record
    unchanged."""
    r = after.get(key)
    out = {"record new": key not in before and r is not None}
    out[f"{n_rows} rows, each with {L}"] = bool(r) and len(r.get("rows", [])) == n_rows and \
        all(L in e for e in r["rows"])
    out["chan and grid"] = bool(r) and r.get("chan") == L and r.get("grid") == "KS+G12"
    if size is not None:
        out[f"{L} size the sample's"] = bool(r) and r.get("sizes", {}).get(L) == size
    out["other records unchanged"] = sorted(k for k in after if k != key) == sorted(before) and \
        all(after[k] == before[k] for k in before)
    return out


def machine():
    return (f"machine {platform.machine()}, {platform.system()} {platform.release()}, Python "
            f"{platform.python_version()}, python-flint {flint.__version__}, mpmath {mp.__version__} "
            f"(backend {mp.libmp.BACKEND})")


def dry_run(workers="2", ladders=LADDERS, build=True, readers=READERS, out=print):
    """The dry run: build_de (if build) and the drows jobs of `ladders` on samples, records in copies under a new
    temporary folder, the checks of the copies, and the readers. Prints through `out`; returns True if every job and
    reader ran and every check passed."""
    t0 = time.time()
    out("w3c3_dryrun.py (W3c run 137; NOTES.md section 156): task W3c3's jobs at omega 4 on samples of their own ³Dᵉ "
        "bases, records in copies under a temporary folder; never a rule row, no row value printed.")
    out(machine())
    ref_drows, ref_build = drows_basis("r2x"), drows_basis("r2xa")
    folder = tempfile.mkdtemp(prefix="w3c3_dryrun_")
    out(f"folder {folder}; workers {workers}")
    ok, sizes = True, {}
    with record_copies(folder) as (lnk, tl):
        lnk0, tl0 = json.load(open(lnk, encoding="utf-8")), json.load(open(tl, encoding="utf-8"))
        jobs = [("build_de r2xa", tail.main, ["build_de", "r2xa", str(OMEGA), workers, VARIANT], ("build_de", "r2xa"))]
        jobs = (jobs if build else []) + [(f"drows {lad}", vpe.main, ["drows", str(OMEGA), lad, workers],
                                           ("drows", lad)) for lad in ladders]
        for i, (name, fn, args, (path, lad)) in enumerate(jobs):
            info = {}
            log = os.path.join(folder, f"job{i}_{name.replace(' ', '_')}.txt")
            with sampled(ref_drows, ref_build, info):
                ran, sec, err = run(fn, args, log)
            size = info.get((path, tuple(pw.LADDERS[lad])))
            sizes[name] = size[0] if size else None
            ok = ok and ran and size is not None
            out(f"  job {name}: ran {ran} ({sec} s; this process {peak_gb()} GB at most); ³Dᵉ sample "
                + (f"{size[0]} functions, {size[1]} of them not in {'r2x' if path == 'drows' else 'r2xa'}'s, of "
                   f"{size[2]}" if size else "not made") + f"; printout {lines_of(log)} lines, not shown"
                + (f"; error {err}" if err else ""))
        lnk1, tl1 = json.load(open(lnk, encoding="utf-8")), json.load(open(tl, encoding="utf-8"))
        checks = [("he_2p_ver_pe_tail_rows.json (copy)", check_tail(tl0, tl1, size=sizes.get("build_de r2xa")))] \
            if build else [("he_2p_ver_pe_tail_rows.json (copy)", {"unchanged": tl1 == tl0})]
        checks.append(("he_2p_ver_lnk_rows.json (copy)", check_lnk(
            lnk0, lnk1, ladders=ladders, sizes={lad: sizes.get(f"drows {lad}") for lad in ladders})))
        for title, res in checks:
            ok = ok and all(res.values())
            out(f"  {title}: " + "; ".join(f"{k} {v}" for k, v in res.items()))
        for i, (name, fn, args) in enumerate(readers):
            log = os.path.join(folder, f"reader{i}_{name}.txt")
            ran, sec, err = run(fn, args, log)
            ok = ok and ran
            out(f"  reader {' '.join(args)}: ran {ran} ({sec} s); printout {lines_of(log)} lines, not shown"
                + (f"; error {err}" if err else ""))
    restored = (vl.OUT, tail.OUT) == OUTS and C.chan_for is vpv.ORIGINAL
    ok = ok and restored
    out(f"  record paths and chan_for put back: {restored}")
    out(f"{round(time.time() - t0)} s in all; this process {peak_gb()} GB at most (its workers not counted)")
    out(f"every job and reader ran and every check passed: {ok}")
    return ok


def main(argv):
    """The printout's lines together at the end (W3c run 143, NOTES.md section 162): W3c3's Do line stops unless the
    last line ends in True, and three earlier lines end in True, so a run stopped before its end leaves no line."""
    lines = []
    ok = dry_run(argv[0] if argv else "2", out=lines.append)
    print("\n".join(lines), flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
