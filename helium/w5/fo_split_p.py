#!/usr/bin/env python3
"""Task W5, run 91: run 81's 3F^o (Q_D) row (fo_transformed_qd_p.row: PT1's transformed sum with stage D12's
u = T3(u_D)) with its quadrature split into parts that run as separate processes, then merged (a tool; every number
from it is an **estimate**; it forms no production row by itself).

    OMP_NUM_THREADS=1 python helium/w5/fo_split_p.py part --omega 10 --omega-f 8 --n 8 --parts 4 --index 0 --out P0.json
    ...                                                                                 (one process per index)
    python helium/w5/fo_split_p.py merge --out ROW.json P0.json P1.json P2.json P3.json

Why. By run 81's timing probe (fo_timing_probe/, NOTES 90i) the row at (Omega, Omega_F, order) = (10, 8, 8) takes
about 43 minutes on one thread, and (10, 7, 8) near 30, at or over the cloud sandbox's guideline of about 30
minutes for one computation. The quadrature is a sum over chunks of points, so it can be split, as pt_split_p.py
(run 68) split PT1's own row for rule PT10.

What is computed. Part k of K runs fo_transformed_qd_p.quadrature_sums, unchanged, with the state (sp1.solve_p at
prec 512, as fo.row forms it) and the 3F^o basis (ps_sources.f_basis(Omega_F)), on the chunks c of the quadrature
(ea_prime.log_rule(n), cut in order into chunks of 1500 points, as quadrature_sums cuts it) with c mod K = k. It
does so by pt_split_p's part_points and rule_replaced, unchanged: quadrature_sums is handed those points in place of
the whole rule, and since a part holds whole chunks in their order, it forms exactly the rule's chunks. merge adds
the parts' sums (for the maxima, check A's two split errors and the largest |X| and |u_D|, the largest of the
parts'; check D's y, which every part draws from the same seed, must be equal in every part) and runs
fo_transformed_qd_p.row, unchanged, with the merged sums in place of its own quadrature, so the state, the exact
matrices, the assembly, every check number and the output are run 81's code's. The only difference from one
process is the order in which the chunks' contributions are added (within a part, then the parts), a rounding
difference of the size of the sums' own rounding, far below the noise model (1e-13 relative).
tests/test_w5_fo_split.py checks this on a small basis against the unsplit row.

Each part records its host, thread count, peak memory and time; merge records the parts' and its own.
"""

import argparse
import json
import os
import pathlib
import resource
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fo_transformed_qd_p as fo  # noqa: E402  (run 81's row code, unchanged)
import ps3_fo_rows_p as ps3  # noqa: E402  (the host record)
import pt_split_p as split  # noqa: E402  (part_points, rule_replaced, encode, decode: unchanged)

CHUNK = 1500                  # fo.row's and PQ2's chunk; split.part_points cuts the rule with pt1.CHUNK, the same
MAX_KEYS = ("split_X", "split_u", "max_X", "max_u")   # maxima over the points, not sums
SAME = ("omega", "omega_f", "quadrature_n", "chunk", "parts", "N", "N_f", "E")

if fo.ep is not split.pt.ep or split.pt1.CHUNK != CHUNK:
    raise ImportError("fo_split_p needs fo_transformed_qd_p and pt_split_p to share ea_prime and the chunk 1500")


def run_part(omega, omega_f, n, parts, index, prec=512, state=None):
    """Part `index` of `parts` of fo.row(omega, omega_f, n): the state (sp1.solve_p(omega, prec), as fo.row forms
    it; or `state`, already formed so) and quadrature_sums on the part's chunks."""
    t0 = time.time()
    host = ps3.host_record()
    st = fo.sp1.solve_p(omega, prec=prec)[0] if state is None else state
    fbasis = fo.ps.f_basis(omega_f)
    points, mine = split.part_points(n, parts, index)
    with split.rule_replaced(points, n):
        acc = fo.quadrature_sums(st, fbasis, n=n, chunk=CHUNK, check_b=True)
    return {"tool": "fo_split_p", "omega": omega, "omega_f": omega_f, "quadrature_n": n, "chunk": CHUNK,
            "parts": parts, "index": index, "chunks": mine, "points": int(points[0].size), "N": len(st.basis),
            "N_f": len(fbasis), "E": st.energy.str(22, radius=False), "sums": split.encode(acc),
            "seconds": round(time.time() - t0), "host": host, "threads": os.environ.get("OMP_NUM_THREADS"),
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def merge_sums(part_records):
    """The parts' sums added (MAX_KEYS: the largest; y: must be equal). Refuses an incomplete or mixed set."""
    if not part_records:
        raise ValueError("no parts")
    p0 = part_records[0]
    K = p0["parts"]
    for p in part_records:
        if p.get("tool") != "fo_split_p" or any(p[k] != p0[k] for k in SAME):
            raise ValueError("the parts do not belong to one row")
    if sorted(p["index"] for p in part_records) != list(range(K)):
        raise ValueError(f"parts {sorted(p['index'] for p in part_records)} are not 0 to {K - 1}")
    full = fo.ep.log_rule(p0["quadrature_n"])[0].size
    nchunks = len(range(0, full, p0["chunk"]))
    if sorted(c for p in part_records for c in p["chunks"]) != list(range(nchunks)) \
            or sum(p["points"] for p in part_records) != full:
        raise ValueError("the parts do not cover the rule's chunks once each")
    accs = [split.decode(p["sums"]) for p in sorted(part_records, key=lambda p: p["index"])]
    keys = list(accs[0])
    if any(list(a) != keys for a in accs):
        raise ValueError("the parts' sums have different keys")
    if any(a["points"] != p["points"] for a, p in zip(accs, sorted(part_records, key=lambda p: p["index"]))):
        raise ValueError("a part's sums were not formed on its own points")
    out = {}
    for k in keys:
        if k == "y":
            if any(not np.array_equal(a[k], accs[0][k]) for a in accs):
                raise ValueError("check D's y differs between parts")
            out[k] = accs[0][k]
        elif k in MAX_KEYS:
            out[k] = max(a[k] for a in accs)
        else:                                       # the sums, the points and the parts' quadrature seconds
            v = accs[0][k]
            for a in accs[1:]:
                v = v + a[k]
            out[k] = v
    out["points"] = int(out["points"])
    return out


def merged_row(part_records, prec=512, noise_eps=1e-13):
    """fo_transformed_qd_p.row, unchanged, with the merged sums in place of its own quadrature."""
    acc = merge_sums(part_records)
    p0 = part_records[0]
    omega, omega_f, n = p0["omega"], p0["omega_f"], p0["quadrature_n"]
    original = fo.quadrature_sums

    def merged(st, fbasis, n=8, chunk=1500, check_b=True, y=None):
        if n != p0["quadrature_n"] or chunk != p0["chunk"] or check_b is not True or y is not None \
                or len(st.basis) != p0["N"] or len(fbasis) != p0["N_f"]:
            raise RuntimeError("the merged sums are for another row")
        return dict(acc)

    fo.quadrature_sums = merged
    try:
        t0 = time.time()
        data = fo.row(omega, omega_f, n=n, chunk=CHUNK, prec=prec, noise_eps=noise_eps, check_b=True)
    finally:
        fo.quadrature_sums = original
    if data["E"] != p0["E"]:
        raise RuntimeError("the merge's state is not the parts' state")
    data["split"] = {"parts": p0["parts"], "part_seconds": [p["seconds"] for p in part_records],
                     "part_hosts": [p["host"] for p in part_records],
                     "part_threads": [p["threads"] for p in part_records],
                     "part_peak_rss_kB": [p["peak_rss_kB"] for p in part_records],
                     "merge_seconds": round(time.time() - t0),
                     "merge_peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    return data


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("part")
    p.add_argument("--omega", type=int, required=True)
    p.add_argument("--omega-f", type=int, required=True)
    p.add_argument("--n", type=int, required=True)
    p.add_argument("--parts", type=int, required=True)
    p.add_argument("--index", type=int, required=True)
    p.add_argument("--out", required=True)
    m = sub.add_parser("merge")
    m.add_argument("--out", required=True)
    m.add_argument("files", nargs="+")
    args = ap.parse_args(argv)
    out = pathlib.Path(args.out)
    if out.exists():
        raise SystemExit(f"{out} exists")
    if args.cmd == "part":
        data = run_part(args.omega, args.omega_f, args.n, args.parts, args.index)
    else:
        data = merged_row([json.loads(pathlib.Path(f).read_text()) for f in args.files])
    out.write_text(json.dumps(data, indent=1, default=float) + "\n")
    print(out)


if __name__ == "__main__":
    main()
