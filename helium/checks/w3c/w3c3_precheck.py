"""W3c run 135: the DGX Spark's Phi(4) strings against the sandbox's, before task W3c3's `drows` jobs (NOTES.md section
154). Blind to the lead (section 0). It reads no row value and forms no number of E_L1.

Why. W3c3's four jobs `he_2p_ver_pe.py drows 4 LADDER WORKERS` (LADDER r2x, r2xa, r2xlo, halfx) build P_ver's ³Dᵉ
part of 2³P on the Spark and only then merge it into the stored record "4 LADDER" of he_2p_ver_lnk_rows.json, which was
made in the sandbox (he_2p_ver_pe.store_merged). That merge asserts that the record's "E" and "<P^2>" strings equal the
job's ("another Phi") and that its k nodes equal the job's, after the whole build and its rows (15 to 55 minutes on 12
workers, W3c3's estimates). The strings come from he_2p_verk.channel_data before its channel loop (dp.State(omega),
he_2p_pwf.a1_direct, dp.first), printed by he_2p_ver_pe.rows_one to 20 ("E") and 16 digits ("<P^2>", "<H_B>"). This
script makes them by the same calls, after rows_one's install(), with no channel (channels=()), and compares them with
the four stored records, and rows_one's k nodes (he_2p_ver_lnk.KS) with each record's, and checks that each record has
the "sizes", "c_L" and "a_L" entries that store_merged fills. Rule HE2P-E1's pre-check (spark_precheck.py, section 143)
compares Phi(6) and Phi(7) by another code path (he_el1p_pver.phi), so it does not cover these.

Run, from the repository root (under a minute):
    OMP_NUM_THREADS=1 python helium/checks/w3c/w3c3_precheck.py > helium/checks/w3c/w3c3_precheck_HOST_output.txt
with HOST `sandbox` or `spark`. The last line is "all equal: True" (exit status 0) if every string and node list
matches. If not (exit status 1), the drows jobs would stop at their last step: do not run them, and say so in the
journal. The line dp.first prints (Phi(4)'s first-order values) is captured, not shown.
"""
import contextlib
import io
import json
import os
import platform
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

OMEGA = 4
LADDERS = ("r2x", "r2xa", "r2xlo", "halfx")
FIELDS = ("E", "<P^2>", "<H_B>")     # store_merged compares the first two; "<H_B>" beside them, as spark_precheck
ENTRIES = ("sizes", "c_L", "a_L")


def strings(omega=OMEGA, ladder="r2x"):
    """rows_one's header strings of Phi(omega), from channel_data with no channel (its path up to the channel loop)."""
    import he_2p_ver_pe as pe
    import he_2p_verk as vk
    pe.install()
    with contextlib.redirect_stdout(io.StringIO()):
        data = vk.channel_data(omega, ladder, 1, channels=())
    return {"E": mp.nstr(data["E"], 20), "<P^2>": mp.nstr(data["<P^2>"], 16), "<H_B>": mp.nstr(data["<H_B>"], 16)}


def machine():
    return (f"machine {platform.machine()}, {platform.system()} {platform.release()}, Python "
            f"{platform.python_version()}, python-flint {flint.__version__}, mpmath {mp.__version__} "
            f"(backend {mp.libmp.BACKEND})")


def check(ladders=LADDERS, omega=OMEGA, make=strings, path=None):
    """(all equal, printed lines). make(omega, ladder) gives the strings (the tests pass made-up ones); path is the
    stored records' file (default he_2p_ver_lnk.OUT)."""
    import he_2p_ver_lnk as vl
    t0 = time.time()
    recs = json.load(open(path or vl.OUT, encoding="utf-8"))
    lines = ["w3c3_precheck.py (W3c run 135; NOTES.md section 154): Phi's strings and the k nodes of W3c3's drows "
             "jobs, made here, against the stored records they merge into. No row value read.", machine()]
    ok = True
    for lad in ladders:
        t = time.time()
        key = f"{omega} {lad}"
        if key not in recs:
            ok = False
            lines.append(f"record {key}: missing")
            continue
        r = recs[key]
        mine = make(omega, lad)
        eq = {f: mine[f] == r.get(f) for f in FIELDS}
        nodes = [e["k"] for e in r["rows"]] == list(vl.KS)
        entries = all(isinstance(r.get(n), dict) for n in ENTRIES)
        ok = ok and all(eq.values()) and nodes and entries
        lines.append(f"record {key} ({round(time.time() - t, 1)} s): "
                     + ", ".join(f"{f} equal {e}" + ("" if e else f" (here {mine[f]}, stored {r.get(f)})")
                                 for f, e in eq.items())
                     + f"; k nodes equal {nodes} ({len(vl.KS)}); entries to fill present {entries}")
    lines.append(f"seconds in all: {round(time.time() - t0, 1)}")
    lines.append(f"all equal: {ok}")
    return ok, lines


if __name__ == "__main__":
    ok, out = check()
    print("\n".join(out))
    sys.exit(0 if ok else 1)
