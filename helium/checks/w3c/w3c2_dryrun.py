"""Task W3c2's jobs, each on a small sample of its own set's channel bases, before the DGX Spark runs them (W3c run
135; NOTES.md section 153).

Every job W3c2's Do line asks for runs here through he_el3p_rows.main, the code path of the command line, with three
things replaced: each channel basis of the set by a sample of it (`sample`: a sub-list of the set's own basis, in its
order, holding its first functions, functions spread over the whole list, its last functions, and functions spread
over those that set r2_w6's basis of the channel lacks, so that each set's own kinds of functions enter: omega 7's
powers in r2_w7, the HALF rungs 15 2^j in half_w6), the shared 2³P state by the omega 2 state, and the record folder
by a temporary one. r2_w7's even group is made as its record will be: panel P1 alone (W3c run 110 made it in the
sandbox) and panels P0,P2 in one job (as W3c2 asks); r2_w7's odd group and half_w6's two groups whole. The three sets
made at full size before (r2_w5, r2_w6, ext_w5) are made the same way, whole, so that the rule has its five sets.
Then `merge` for every set, `he_el3p.load`, a check that each group's part files agree in their header fields
(`parts_agree`), and the rule's last step, he_el3p.helium(), on the five merged sample records with the rule's own
constants of each omega (he_el3p.constants), its printout captured and not shown.

It shows that each of W3c2's jobs runs to its end on its own set's kinds of functions and writes files that `merge`
and the rule take. It does not show the jobs' time or memory at full size, nor anything at the rule's state omega.
Never a rule row: the omega 2 state, sampled bases, files under /tmp. It prints no row value, no I3 and no guard value.

`parts SET` compares the header fields of SET's part files in he_el3p_rows/ (the real folder), group by group: every
field but the rows, the panels, the seconds and the k = 0 value (only a file with P0 has it). It prints the number of
part files per group and the names of the fields that differ, never a value, and exits with 1 if any differ. For
r2_w7, whose even group's P1 was made in the sandbox and whose P0,P2 is to be made on the Spark, it shows whether the
two machines' builds agree at every stored digit (E and N at 60 digits) before `merge`, which does not compare them.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/w3c2_dryrun.py [WORKERS]
      python helium/checks/w3c/w3c2_dryrun.py parts SET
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

import he_2p_sub_rows  # noqa: E402,F401  (puts R3c's and the wavefunctions' folders on sys.path)
import he_2p_channels as hc  # noqa: E402
import he_2p_t0 as t0  # noqa: E402
import he_el3p as R  # noqa: E402
import he_el3p_rows as RR  # noqa: E402
import states  # noqa: E402

OMEGA_DRY = 2
REF = "r2_w6"                   # the largest R2 set made at full size in the sandbox (runs 108 and 109)
N_FRONT = {"Po": 20, "S": 20, "Fo": 10, "Do": 10, "Pe": 10, "De": 10}   # 3Po's own level and 3S's 2³S level
N_SPREAD, N_LAST, N_OWN = 4, 2, 6
ALL = ("P0", "P1", "P2")
# W3c2's Do line: r2_w7's odd group, its even group's P0,P2, and half_w6's two groups
SPARK = (("r2_w7", "odd", ALL), ("r2_w7", "even", ("P0", "P2")), ("half_w6", "odd", ALL), ("half_w6", "even", ALL))
# made in the sandbox: r2_w7's even P1 (run 110), and r2_w5, r2_w6 and ext_w5 (runs 68, 107 to 109)
SANDBOX = (("r2_w7", "even", ("P1",)),) + tuple((s, g, ALL) for s in ("r2_w5", "r2_w6", "ext_w5")
                                                for g in ("odd", "even"))
SKIP = ("rows", "panels", "seconds", "Q_N(0) part")     # fields `parts_agree` does not compare
_ORIG = {"t_chan": t0.t_chan, "chan_for": hc.chan_for, "solve_state": states.solve_state}


def _key(f):
    return repr(f)


def spread(items, m):
    """m items at evenly spaced places of the list (all of them if it is no longer than m)."""
    if len(items) <= m:
        return list(items)
    return [items[(i * len(items)) // m] for i in range(m)]


def sample(full, ref, front):
    """A sub-list of `full`, in its order: its first `front` items, N_SPREAD spread over it, its last N_LAST, and
    N_OWN spread over those not in `ref`. Returns (the sub-list, how many of it are not in ref)."""
    ref_keys = {_key(f) for f in ref}
    own = [f for f in full if _key(f) not in ref_keys]
    chosen = {_key(f) for f in list(full[:front]) + spread(full, N_SPREAD) + list(full[-N_LAST:]) + spread(own, N_OWN)}
    out = [f for f in full if _key(f) in chosen]
    return out, sum(_key(f) not in ref_keys for f in out)


def full_bases(name):
    """{L: the set's full channel basis}, by the unpatched builders that SubRows calls."""
    omega, ladder = RR.SETS[name]
    sets = states.STATE_SETUPS["2^3P"]["sets"]
    steep = RR.LADDERS[ladder]
    return {**_ORIG["t_chan"](omega, sets, steep=steep), **_ORIG["chan_for"](omega, sets, 0, steep=steep)}


def samples(names):
    """{(omega, steep): {L: sampled basis}} and {set: {L: (sampled size, of it not in r2_w6's, full size)}}."""
    ref = full_bases(REF)
    out, info = {}, {}
    for n in names:
        b = full_bases(n)
        omega, ladder = RR.SETS[n]
        key = (omega, tuple(RR.LADDERS[ladder]))
        out[key], info[n] = {}, {}
        for L, v in b.items():
            assert len({_key(f) for f in v}) == len(v), f"{n} {L}: two functions with one repr"
            out[key][L], own = sample(v, ref[L], N_FRONT[L])
            info[n][L] = (len(out[key][L]), own, len(v))
    return out, info


@contextlib.contextmanager
def patched(bases_of, out_dir, omega=OMEGA_DRY):
    """he_el3p_rows and he_el3p with the sampled bases, the omega-state and the records in out_dir; restored after."""
    old_out, old_rows = RR.OUT, R.ROWS

    def t_chan(p_omega, sets, steep=(), **kw):
        full = _ORIG["t_chan"](p_omega, sets, steep=steep, **kw)
        return {L: list(bases_of[(p_omega, tuple(steep))][L]) for L in full}

    def chan_for(p_omega, sets, extra=0, steep=(), **kw):
        full = _ORIG["chan_for"](p_omega, sets, extra, steep=steep, **kw)
        return {L: list(bases_of[(p_omega, tuple(steep))][L]) for L in full}

    def solve_state(name, p_omega, *a, **kw):
        return _ORIG["solve_state"](name, omega, *a, **kw)

    t0.t_chan, hc.chan_for, states.solve_state = t_chan, chan_for, solve_state
    RR.OUT, R.ROWS = out_dir, out_dir
    try:
        yield
    finally:
        t0.t_chan, hc.chan_for, states.solve_state = _ORIG["t_chan"], _ORIG["chan_for"], _ORIG["solve_state"]
        RR.OUT, R.ROWS = old_out, old_rows


def part_files(name, folder):
    """{group: [(file name, record)]}: the files `merge` would join, by its own name test."""
    parts = {"odd": [], "even": []}
    for f in sorted(os.listdir(folder)):
        for g in parts:
            if f == f"{name}_{g}.json" or (f.startswith(f"{name}_{g}_") and f.endswith(".json")):
                parts[g].append((f, json.load(open(os.path.join(folder, f), encoding="utf-8"))))
    return parts


def parts_agree(name, folder):
    """{group: (number of part files, sorted names of the header fields that differ between them)}; a field missing
    from one file counts as differing. Rows, panels, seconds and the k = 0 value are not compared."""
    out = {}
    for g, files in part_files(name, folder).items():
        keys = set().union(*(set(d) for _, d in files)) - set(SKIP) if files else set()
        diff = sorted(k for k in keys if any(k not in d or d[k] != files[0][1].get(k) for _, d in files))
        out[g] = (len(files), diff)
    return out


def _run(name, group, panels, workers):
    buf = io.StringIO()
    t = time.time()
    with contextlib.redirect_stdout(buf):
        info = RR.main(name, group, workers, panels)
    return info, time.time() - t


def dry_run(workers=2, out_dir=None):
    """Every job of SPARK and SANDBOX on its sample, the five merges, the part checks and the rule's last step. Returns
    the printout's lines; its last line ends in True if all of it ran."""
    t_all = time.time()
    names = list(R.SETS)
    bases_of, info = samples(names)
    lines = [f"W3c2's jobs on samples of each set's own bases, the 2³P state at omega {OMEGA_DRY}, {workers} workers "
             "(he_el3p_rows.main; never a rule row; no row value, I3 or guard value printed)"]
    for n in names:
        lines.append(f"  {n} (omega {RR.SETS[n][0]}, {RR.SETS[n][1]}): " + ", ".join(
            f"{L} {s} of {f} ({o} not in {REF}'s)" for L, (s, o, f) in info[n].items()))
    ok = True
    folder = out_dir or tempfile.mkdtemp(prefix="w3c2_dryrun_")
    with patched(bases_of, folder):
        for label, jobs in (("Spark (W3c2's Do line)", SPARK), ("made in the sandbox before", SANDBOX)):
            for name, group, panels in jobs:
                cmd = f"{name} {group} {workers}" + ("" if panels == ALL else " " + ",".join(panels))
                try:
                    d, sec = _run(name, group, panels, workers)
                    rows = d["rows"]
                    nodes = [(r["panel"], r["i"]) for r in rows]
                    good = (len(nodes) == len(set(nodes)) == 12 * len(panels)
                            and {r["panel"] for r in rows} == set(panels)
                            and all(k in r for r in rows for k in ("k", "kR", "kS", "est"))
                            and ("Q_N(0) part" in d) == ("P0" in panels))
                    ok &= good
                    lines.append(f"  {label}: {cmd}: ran, {len(rows)} rows, fields as merge needs: {good} "
                                 f"({sec:.0f} s)")
                except Exception as e:  # noqa: BLE001  (report every failing job, then go on)
                    ok = False
                    lines.append(f"  {label}: {cmd}: FAILED: {type(e).__name__}: {str(e)[:300]}")
        grid = [g[2] for g in R.grid()]
        for n in names:
            try:
                m = RR.merge(n)
                rows, poles, _ = R.load(n)
                cover = [r["k"] for r in m["rows"]] == grid and set(rows) == set(grid)
                guards = (sum("(a)" in r for r in m["rows"]) == 3 and sum("(e)" in r for r in m["rows"]) == 1)
                agree = parts_agree(n, folder)
                same = all(not diff for _, diff in agree.values())
                ok &= cover and guards and same and len(poles) == 2
                lines.append(f"  merge {n}: from " + ", ".join(f"{g} {c} file{'s' if c > 1 else ''}"
                                                              for g, (c, _) in agree.items())
                             + f"; grid covered once: {cover}; three (a) and one (e): {guards}; "
                             f"part headers equal: {same}; load: True")
            except Exception as e:  # noqa: BLE001
                ok = False
                lines.append(f"  merge {n}: FAILED: {type(e).__name__}: {str(e)[:300]}")
        try:
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                value, u, g = R.helium()
            lines.append(f"  he_el3p.helium() on the five merged sample records with the rule's constants: ran, "
                         f"{len(u)} u terms, {len(g)} guards, {len(buf.getvalue().splitlines())} lines (not shown)")
        except Exception as e:  # noqa: BLE001
            ok = False
            lines.append(f"  he_el3p.helium(): FAILED: {type(e).__name__}: {str(e)[:300]}")
    lines.append(f"  {time.time() - t_all:.0f} s in all; every job ran, every set merged and loaded, its part files' "
                 f"headers equal, and the rule's last step ran: {ok}")
    return lines


def parts_main(name):
    agree = parts_agree(name, R.ROWS)
    lines = [f"{name}'s part files in he_el3p_rows/ (header fields but rows, panels, seconds and the k = 0 value; no "
             "value printed):"]
    for g, (count, diff) in agree.items():
        if not count:
            lines.append(f"  {g}: no file")
            continue
        lines.append(f"  {g}: {count} file{'' if count == 1 else 's'}"
                     + (f", fields that differ: {', '.join(diff)}" if diff else ", header fields equal"))
    same = all(count and not diff for count, diff in agree.values())
    lines.append(f"  every group present and its part files' header fields equal: {same}")
    return lines, same


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "parts":
        out, same = parts_main(a[1])
        print("\n".join(out))
        sys.exit(0 if same else 1)
    for line in dry_run(int(a[0]) if a else 2):
        print(line, flush=True)
