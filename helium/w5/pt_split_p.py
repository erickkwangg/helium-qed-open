#!/usr/bin/env python3
"""Task W5, run 68: rule PT1's row (pt_transformed_p.row) with its quadrature split into parts that run as separate
processes, then merged (a tool; every number from it is an **estimate**; it forms no production row by itself).

    OMP_NUM_THREADS=2 python helium/w5/pt_split_p.py part --omega 12 --n 10 --parts 2 --index 0 --out P0.json
    OMP_NUM_THREADS=2 python helium/w5/pt_split_p.py part --omega 12 --n 10 --parts 2 --index 1 --out P1.json
    python helium/w5/pt_split_p.py merge --out ROW.json P0.json P1.json

Why. PT1's row at (Omega, order) = (12, 8) took 2,033 s on two threads (rule PT2), 1,573 s of it in the quadrature,
and order 10 needs about 1.8 times order 8's quadrature time (PT1's rows at Omega = 6). One process at (12, 10) would
take near 55 minutes, beyond the cloud sandbox's guideline of about 30 minutes for one computation. The quadrature is a
sum over chunks of points, so it can be split.

What is computed. Part k of K runs pt_transformed_p.quadrature_sums, unchanged, with PT1's settings, on the chunks c of
PT1's quadrature (ea_prime.log_rule(n), cut in order into chunks of 1500 points, as quadrature_sums cuts it) with
c mod K = k. It does so by handing quadrature_sums those points in place of the whole rule; since a part holds whole
chunks in their order, quadrature_sums forms exactly PT1's chunks, and the last, short chunk stays last. merge adds
the parts' sums (the larger of the parts' two check A numbers, which are maxima; check D's y, which every part draws
from the same seed, must be equal) and runs pt_transformed_p.row, unchanged, with the merged sums in place of its own
quadrature, so the state, the exact matrices, the assembly, every check number and the output are PT1's code's. The
only difference from one process is the order in which the chunks' contributions are added (within a part, then the
parts), a rounding difference of the size of the sums' own rounding, far below the noise model (1e-13 relative).
tests/test_w5_pt_split.py checks this on small bases against the unsplit row.

Each part records its host, thread count, peak memory and time; merge records the parts' and its own.
"""

import argparse
import contextlib
import json
import os
import pathlib
import resource
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ps3_fo_rows_p as ps3  # noqa: E402  (the host record)
import pt1_spin_rows_p as pt1  # noqa: E402  (PT1's settings: chunk 1500, noise size 1e-13)
import pt_transformed_p as pt  # noqa: E402  (PT1's row code, unchanged)

MAX_KEYS = ("checkA", "checkA_scale")  # maxima over the points, not sums


def part_points(n, parts, index, chunk=pt1.CHUNK):
    """The points of PT1's quadrature at order n that belong to part `index` of `parts`: whole chunks c (in order)
    with c mod parts = index. Returns (the rule's arrays restricted to those points, the chunk numbers)."""
    if not (isinstance(parts, int) and parts >= 1 and isinstance(index, int) and 0 <= index < parts):
        raise ValueError(f"bad part {index} of {parts}")
    full = pt.ep.log_rule(n)
    size = full[0].size
    starts = list(range(0, size, chunk))
    mine = [c for c in range(len(starts)) if c % parts == index]
    idx = np.concatenate([np.arange(starts[c], min(starts[c] + chunk, size)) for c in mine]) if mine else \
        np.zeros(0, dtype=int)
    return tuple(a[idx] for a in full), mine


@contextlib.contextmanager
def rule_replaced(points, n):
    """ea_prime.log_rule, as pt_transformed_p sees it, returns `points` when called with order n."""
    original = pt.ep.log_rule

    def subset(order=8, *args, **kwargs):
        if order != n or args or kwargs:
            raise RuntimeError("the split quadrature was asked for another rule")
        return points

    pt.ep.log_rule = subset
    try:
        yield
    finally:
        pt.ep.log_rule = original


def encode(acc):
    """quadrature_sums' dict as a JSON-safe list of [key, value] (floats by repr, so they round-trip exactly)."""
    out = []
    for k, v in acc.items():
        key = list(k) if isinstance(k, tuple) else [k]
        if isinstance(v, np.ndarray):
            out.append([key, "array", [float(x) for x in v]])
        else:
            out.append([key, "float", float(v)])
    return out


def decode(items):
    acc = {}
    for key, kind, v in items:
        k = tuple(key) if len(key) > 1 else key[0]
        acc[k] = np.array(v, dtype=float) if kind == "array" else float(v)
    return acc


def run_part(omega, n, parts, index, prec=512, log=print, ys=None, state=None):
    """Part `index` of `parts`: the state at omega (PT1's sp1.solve_p) and quadrature_sums on its chunks.
    ys (rule PT10): check D's y per family, passed to quadrature_sums (None: PT1's one y from its seed). state: the
    state already formed by sp1.solve_p(omega, prec) (PT10 forms it once per part to build ys); None forms it here."""
    t0 = time.time()
    host = ps3.host_record()
    st = pt.sp1.solve_p(omega, prec=prec)[0] if state is None else state
    points, mine = part_points(n, parts, index)
    with rule_replaced(points, n):
        acc = (pt.quadrature_sums(st, n=n, chunk=pt1.CHUNK, check_b=True, log=log) if ys is None else
               pt.quadrature_sums(st, n=n, chunk=pt1.CHUNK, check_b=True, log=log, ys=ys))
    return {"tool": "pt_split_p", "omega": omega, "quadrature_n": n, "chunk": pt1.CHUNK, "parts": parts,
            "index": index, "chunks": mine, "points": int(points[0].size), "N": len(st.basis),
            "E": st.energy.str(22, radius=False), "sums": encode(acc), "seconds": round(time.time() - t0),
            "host": host, "threads": os.environ.get("OMP_NUM_THREADS"),
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def merge_sums(part_records):
    """The parts' sums added (MAX_KEYS: the larger; y: must be equal). Refuses an incomplete or mixed set."""
    if not part_records:
        raise ValueError("no parts")
    p0 = part_records[0]
    K = p0["parts"]
    same = ("omega", "quadrature_n", "chunk", "parts", "N", "E")
    for p in part_records:
        if p.get("tool") != "pt_split_p" or any(p[k] != p0[k] for k in same):
            raise ValueError("the parts do not belong to one row")
    if sorted(p["index"] for p in part_records) != list(range(K)):
        raise ValueError(f"parts {sorted(p['index'] for p in part_records)} are not 0 to {K - 1}")
    full = pt.ep.log_rule(p0["quadrature_n"])[0].size
    nchunks = len(range(0, full, p0["chunk"]))
    if sorted(c for p in part_records for c in p["chunks"]) != list(range(nchunks)) \
            or sum(p["points"] for p in part_records) != full:
        raise ValueError("the parts do not cover the rule's chunks once each")
    accs = [decode(p["sums"]) for p in sorted(part_records, key=lambda p: p["index"])]
    keys = list(accs[0])
    if any(list(a) != keys for a in accs):
        raise ValueError("the parts' sums have different keys")
    out = {}
    for k in keys:
        if k == "y" or (isinstance(k, tuple) and len(k) == 2 and k[1] == "y"):   # PT1's y, or PT10's per family
            if any(not np.array_equal(a[k], accs[0][k]) for a in accs):
                raise ValueError("check D's y differs between parts")
            out[k] = accs[0][k]
        elif k in MAX_KEYS:
            out[k] = max(a[k] for a in accs)
        else:
            v = accs[0][k]
            for a in accs[1:]:
                v = v + a[k]
            out[k] = v
    return out


def merged_row(part_records, prec=512, log=print):
    """pt_transformed_p.row, unchanged, with the merged sums in place of its own quadrature."""
    acc = merge_sums(part_records)
    p0 = part_records[0]
    omega, n = p0["omega"], p0["quadrature_n"]
    original = pt.quadrature_sums

    def merged(st, n=8, chunk=1500, check_b=True, log=print):
        if n != p0["quadrature_n"] or chunk != p0["chunk"] or check_b is not True or len(st.basis) != p0["N"]:
            raise RuntimeError("the merged sums are for another row")
        return dict(acc)

    pt.quadrature_sums = merged
    try:
        t0 = time.time()
        data = pt.row(omega, n=n, chunk=pt1.CHUNK, prec=prec, noise_eps=pt1.NOISE_EPS, check_b=True, log=log)
    finally:
        pt.quadrature_sums = original
    if data["E"] != p0["E"]:
        raise RuntimeError("the merge's state is not the parts' state")
    data["split"] = {"parts": p0["parts"], "part_seconds": [p["seconds"] for p in part_records],
                     "part_hosts": [p["host"] for p in part_records],
                     "part_threads": [p["threads"] for p in part_records],
                     "part_peak_rss_kB": [p["peak_rss_kB"] for p in part_records],
                     "merge_seconds": round(time.time() - t0)}
    return data


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("part")
    p.add_argument("--omega", type=int, required=True)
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
        data = run_part(args.omega, args.n, args.parts, args.index)
    else:
        data = merged_row([json.loads(pathlib.Path(f).read_text()) for f in args.files])
    out.write_text(json.dumps(data, indent=1, default=float) + "\n")
    print(out)


if __name__ == "__main__":
    main()
