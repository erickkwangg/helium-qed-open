"""Task R3 (W2): the Lanczos solver (lanczos.py) against the eigen-decomposition (bethe_log.py)
on hydrogen 1s, same basis and precision (estimates; a consistency check of two code paths).

    python helium/w2/lanczos_check.py > helium/w2/lanczos_check_output.txt

Ladder alpha = 2^j/2 with five powers per rung, as in hydrogen_1s.py. The helium comparisons
(the same 20 digits for two bases) are in bethe_helium_runs.json, key "lanczos_runs".
"""
import pathlib
import sys
import time

import flint

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hydrogen_bethe as hb  # noqa: E402

CASES = ((12, 256), (20, 320), (34, 768))                       # (rungs, bits)


def main():
    print("Hydrogen 1s, Z = 1: ln k0 by the eigen-decomposition (QR) and by the Lanczos solver (estimates)")
    print("Times are from one run on a shared machine and are not reproducible to better than a factor of 2.")
    for steps, prec in CASES:
        t0 = time.time()
        qr = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), steps, 5, prec=prec)
        t1 = time.time()
        lz = hb.hydrogen_bethe("1s", 1, (1, 2), (2, 1), steps, 5, prec=prec, solver="lanczos")
        t2 = time.time()
        flint.ctx.prec = prec
        print(f"rungs {steps}, functions {qr['n']}, {prec} bits: QR {t1 - t0:.1f} s, Lanczos {t2 - t1:.1f} s")
        print(f"  ln k0 (QR)      = {qr['lnk0'].str(30, radius=False)}")
        print(f"  ln k0 (Lanczos) = {lz['lnk0'].str(30, radius=False)}")
        print(f"  difference = {float(lz['lnk0'] - qr['lnk0']):.1e}, D relative difference = "
              f"{float((lz['D'] - qr['D']) / qr['D']):.1e}")
        print(f"  Lanczos checks: trace {lz['checks']['trace_rel']:.1e}, trace of the square "
              f"{lz['checks']['trace2_rel']:.1e}, trapezoid step halved {lz['checks']['trapezoid_rel']:.1e}")


if __name__ == "__main__":
    main()
