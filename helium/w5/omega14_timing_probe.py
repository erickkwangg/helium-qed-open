#!/usr/bin/env python3
"""Task W5, run 56: a timing and memory probe for an Omega = 14 row of S_HR(2^3P) in rule SP6's long-double form
(NOTES 64h item 2). Not a rule and not a row: no value of S_HR is formed, and nothing here is used by any rule.

    OMP_NUM_THREADS=1 python helium/w5/omega14_timing_probe.py    # writes omega14_timing_probe_output.txt

It is run 53's probe (omega12_timing_probe.probe, unchanged) at Omega = 14 only: sp1_shr_p.solve_p(14, prec=512)
(the basis, its matrices and the 512-bit solve), then sp6_shr_p_ld.vectors_free_ld once with no chunk (its set-up)
and once on three chunks of the order-8 quadrature (chunk 1500). It prints N, the state's energy, the times, the
estimate of one part of K = 4 and of K = 8 (matrices + set-up + 1454/K x the time per chunk) and the peak memory.
Run 53's probe at Omega = 12 read 24.8 min per part of 4 and 2.0 GB; SP8's parts then took 22.3 to 22.7 min alone.
"""

import os
import pathlib
import resource
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import omega12_timing_probe as p12  # noqa: E402

OMEGA = 14


def main():
    n_points = p12.ep.log_rule(p12.N_QUAD)[0].size
    lines = ["W5 run 56: timing probe for an Omega = 14 row of S_HR(2^3P) in rule SP6's long-double form "
             "(omega14_timing_probe.py; not a rule, no value)",
             f"quadrature order {p12.N_QUAD}: {n_points} points, chunk {p12.CHUNK}; OMP_NUM_THREADS = "
             f"{os.environ.get('OMP_NUM_THREADS')}; os.cpu_count() = {os.cpu_count()}"]
    p12.probe(OMEGA, n_points, lines)
    # probe() estimates one part of p12.K = 4; add the estimate for 8 parts from the same numbers.
    words = lines[-1]
    print(words, flush=True)
    C = -(-n_points // p12.CHUNK)
    lines.append(f"chunks in all: {C}; peak memory at the end {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB")
    text = "\n".join(lines)
    print(text)
    (HERE / "omega14_timing_probe_output.txt").write_text(text + "\n")


if __name__ == "__main__":
    main()
