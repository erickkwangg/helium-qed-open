"""Do the rule's rows at Phi(7) depend on Phi(6) having been made first in the same process? (W3c run 134, after the
first push; NOTES.md section 152.)

Run 131 made set C4's P_pwf panel P0 with Phi(6), then Phi(7), in one process; runs 132 and 133 made its panels P1 and
P2 one Phi per process; C4's 3Pe job (run 124) and the Spark's M5 and C4 jobs make both Phis in one process. No node
was made both ways, so the full-size records cannot show whether the order matters. This makes, on w3c4_dryrun's
sample of C4's bases (not the rule's basis, so never a rule row; files under /tmp), P_pwf's rows and P_ver's 3S rows
on all 36 nodes of G(12) twice, each through its driver's `build`: in process A with the Phis (6, 7), as the jobs run,
and in process B with Phi(7) alone. Then it compares the two Phi(7) records field by field and row by row, times and
`made_by` aside. It prints only which fields are equal (True or False) and counts, no value.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/w3c4_phi_order.py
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

TIMES = ("seconds", "seconds attach", "seconds channel", "seconds phi", "seconds rows", "seconds total", "made_by")
FILES = ("C4_pwf_phi7.json", "C4_verS_phi7.json")


def make(phis, out_dir, workers=2):
    """P_pwf's and P_ver's 3S records of C4's sample at the given Phis, through the drivers' build (printouts kept)."""
    import he_el1p_pwf_rows as PR
    import he_el1p_rows as R
    import he_el1p_rule as H
    import w3c4_dryrun as D
    b = D.samples(("C4",))[0]["C4"]
    spec = H.SETS["C4"]
    with contextlib.redirect_stdout(io.StringIO()):
        PR.build("C4_pwf", spec["omega_ch"], spec["ladder"], spec["s"][0], workers, phis, H.G12, out_dir=out_dir,
                 bases=b)
        R.build("C4_verS", "S", spec["omega_ch"], spec["ladder"], H.s_words(spec), workers, phis, H.G12,
                out_dir=out_dir, basis=b["S"])


def timeless(rec):
    out = {k: v for k, v in rec.items() if k not in TIMES}
    out["rows"] = [{k: v for k, v in r.items() if k != "seconds"} for r in rec["rows"]]
    return out


def compare(a, b):
    """({field: equal}, rows equal, rows) over both records' fields, times and made_by aside."""
    ta, tb = timeless(a), timeless(b)
    eq = {f: ta.get(f) == tb.get(f) for f in sorted(set(ta) | set(tb))}
    rows = sum(x == y for x, y in zip(ta["rows"], tb["rows"]))
    return eq, rows, max(len(ta["rows"]), len(tb["rows"]))


def main(argv):
    if argv and argv[0] == "make":
        make(tuple(int(x) for x in argv[1].split(",")), argv[2])
        return True
    t0 = time.time()
    d = {k: tempfile.mkdtemp(prefix=f"w3c4_phi_order_{k}_") for k in "AB"}
    env = dict(os.environ, OMP_NUM_THREADS="1")
    me = os.path.abspath(__file__)
    procs = {"A": subprocess.Popen([sys.executable, me, "make", "6,7", d["A"]], env=env),
             "B": subprocess.Popen([sys.executable, me, "make", "7", d["B"]], env=env)}
    code = {k: p.wait() for k, p in procs.items()}
    files = {k: sorted(os.listdir(v)) for k, v in d.items()}
    print(f"W3c run 134: rows at Phi(7) after Phi(6) in one process (A) against Phi(7) alone (B), on w3c4_dryrun's "
          f"sample of C4's bases (never a rule row; no value printed); 2 workers each, A and B side by side, "
          f"{round(time.time() - t0)} s; exit codes A {code['A']}, B {code['B']}")
    print(f"  files A: {' '.join(files['A'])}; files B: {' '.join(files['B'])}")
    ok = code["A"] == 0 and code["B"] == 0
    for name in FILES:
        a, b = (json.load(open(os.path.join(d[k], name), encoding="utf-8")) for k in "AB")
        eq, rows, n = compare(a, b)
        same = all(eq.values())
        ok &= same
        print(f"  {name}: {len(eq)} fields compared, all equal: {same}; rows equal {rows} of {n}"
              + ("" if same else f"; fields that differ: {', '.join(f for f, v in eq.items() if not v)}"))
    print(f"the order of the Phis changes nothing on this sample: {ok}")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
