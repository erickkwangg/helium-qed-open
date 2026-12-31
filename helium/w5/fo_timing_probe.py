#!/usr/bin/env python3
"""Task W5, run 81: time fo_transformed_qd_p.quadrature_sums at production-like sizes without forming any row.

    python helium/w5/fo_timing_probe.py --omega 10 --omega-f 6 --n 8 --chunks 30 [--out FILE.json]

It solves the 2^3P state, builds the 3F^o basis, and runs the tool's quadrature loop on the first `chunks` chunks
of ea_prime.log_rule(n) only (the cost per point does not depend on where the point lies). The partial sums are
discarded: nothing is printed or kept but times, sizes and the peak memory, so no row or partial row of any size is
known from it. The exact 3F^o matrices are not built; PS3's to PS6's committed rows record their times
(`seconds_matrices`, `seconds_solve`). The estimate of a whole row's quadrature is the time per chunk times the
number of chunks (an estimate; one thread).
"""

import argparse
import json
import math
import pathlib
import resource
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fo_transformed_qd_p as fo  # noqa: E402


def probe(omega, omega_f, n=8, chunks=30, chunk=1500):
    t0 = time.time()
    st, _, _ = fo.sp1.solve_p(omega, prec=512)
    t_state = time.time() - t0
    fbasis = fo.ps.f_basis(omega_f)
    full = fo.ep.log_rule(n)
    total = int(full[0].size)
    m = min(total, chunks * chunk)
    part = tuple(a[:m] for a in full[:4])
    original = fo.ep.log_rule
    fo.ep.log_rule = lambda _n: part
    try:
        t1 = time.time()
        fo.quadrature_sums(st, fbasis, n=n, chunk=chunk)       # sums discarded
        t_q = time.time() - t1
    finally:
        fo.ep.log_rule = original
    used = math.ceil(m / chunk)
    all_chunks = math.ceil(total / chunk)
    return {"omega": omega, "N": len(st.basis), "omega_f": omega_f, "N_f": len(fbasis), "quadrature_n": n,
            "points": total, "chunk": chunk, "chunks_timed": used, "chunks_total": all_chunks,
            "seconds_state": round(t_state, 1), "seconds_timed": round(t_q, 1),
            "seconds_per_chunk": t_q / used, "estimated_quadrature_seconds": round(t_q / used * all_chunks),
            "peak_rss_kB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--omega", type=int, default=10)
    ap.add_argument("--omega-f", type=int, default=6)
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--chunks", type=int, default=30)
    ap.add_argument("--out")
    args = ap.parse_args(argv)
    out = probe(args.omega, args.omega_f, n=args.n, chunks=args.chunks)
    text = json.dumps(out, indent=1) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
