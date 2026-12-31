#!/usr/bin/env python3
"""Task W5, run 53: a timing probe for an Omega = 12 row of S_HR(2^3P) in rule SP6's long-double form (NOTES 62i).
Not a rule and not a row: no value of S_HR is formed, and nothing here is used by any rule.

    OMP_NUM_THREADS=1 python helium/w5/omega12_timing_probe.py    # writes omega12_timing_probe_output.txt

For Omega = 10 (to calibrate against SP6's committed parts, which took 85 to 87 s of matrices and 715 to 717 s in
all, each over 363 or 364 of the 1454 chunks) and Omega = 12, it times what each of SP6's K = 4 parts does:
sp1_shr_p.solve_p(omega, prec=512) (the basis, its matrices and the 512-bit solve), then
sp6_shr_p_ld.vectors_free_ld once with no chunk (its set-up: the whole quadrature, the state's evaluator and the
basis in long double, which a part does once) and once on three chunks of the order-8 quadrature (the first, a
middle and the second last, chunk 1500). The time per chunk is the difference divided by 3. It prints the times,
the estimate of one part (matrices + set-up + 1454/4 x the time per chunk), the peak memory, and the state's energy
at each Omega as a check that the solve ran (the Omega = 10 energy is SP6's committed one). A first version timed
one call per chunk, so each chunk's time included the set-up; it was stopped during its Omega = 12 solve.
"""

import os
import pathlib
import resource
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
import ea_prime as ep  # noqa: E402
import pfree_trial as pf  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
import sp6_shr_p_ld as sp6  # noqa: E402

CHUNK, N_QUAD, K = 1500, 8, 4


def probe(omega, n_points, lines):
    t0 = time.time()
    st, _, _ = sp1.solve_p(omega, prec=512)
    t1 = time.time()
    N = len(st.basis)
    C = -(-n_points // CHUNK)
    picks = [0, C // 2, C - 2]
    y = np.random.default_rng(pf.Y_SEED).standard_normal(N)
    t = time.time()
    sp6.vectors_free_ld(st, st.energy.mid(), n=N_QUAD, chunk=CHUNK, y=y, starts=[])
    t_setup = time.time() - t
    t = time.time()
    sp6.vectors_free_ld(st, st.energy.mid(), n=N_QUAD, chunk=CHUNK, y=y, starts=[i * CHUNK for i in picks])
    t_three = time.time() - t
    mean = (t_three - t_setup) / len(picks)
    part = (t1 - t0) + t_setup + (C / K) * mean
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    lines.append(f"Omega = {omega}: N = {N}, E = {st.energy.str(22, radius=False)}; matrices and solve {t1 - t0:.0f} s; "
                 f"set-up {t_setup:.1f} s; chunks {picks} of {C}: {t_three:.1f} s with the set-up, so {mean:.2f} s "
                 f"per chunk; one part of {K} estimated at {part:.0f} s ({part / 60:.1f} min); peak memory so far "
                 f"{rss:.0f} MB")


def main():
    n_points = ep.log_rule(N_QUAD)[0].size
    lines = ["W5 run 53: timing probe for an Omega = 12 row of S_HR(2^3P) in rule SP6's long-double form "
             "(omega12_timing_probe.py; not a rule, no value)",
             f"quadrature order {N_QUAD}: {n_points} points, chunk {CHUNK}; OMP_NUM_THREADS = "
             f"{os.environ.get('OMP_NUM_THREADS')}; three other single-thread processes shared the 4 cores"]
    for omega in (10, 12):
        probe(omega, n_points, lines)
        print(lines[-1], flush=True)
    text = "\n".join(lines)
    print(text)
    (HERE / "omega12_timing_probe_output.txt").write_text(text + "\n")


if __name__ == "__main__":
    main()
