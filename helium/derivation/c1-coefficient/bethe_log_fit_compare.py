"""H2 run 7: how well do YP10's own Bethe-logarithm values fix c1? Fits of ln(k0/Z^2) for 2^3S, Z = 2..12, against
our direct l1 (exploratory, D-003).

Source: YP10 = arXiv:1001.0406v2, helike8.tex, Table `tab:bethelog` (lines 1220-1262), column 2^3S (the third number
column), rows Z = 2..12 (the first line of each Z, i.e. YP10's own values, not the comparison rows of Korobov and of
Drake and Goldman). The LaTeX numbers carry thin spaces "\\," and a stray "x" between digit groups, and a final
"(n)" uncertainty; the reading below removes them. Hand transcription (HAND) and a mechanical reading of the LaTeX
(--source helike8.tex) must agree; no blind checker yet.

Fits: ln(k0/Z^2) = c0 + c1/Z + ... + c_n/Z^n with c0 fixed at the hydrogenic value, least squares (unweighted; the
printed uncertainties are 1e-10 to 1e-9, far below the truncation error of the fits), for n = 3..7 terms and Z from
Zmin = 2, 3, 4 to 12. The spread of c1 over these fits is the fit's own uncertainty (as run 6 did for beta_L). Then
c1 is fixed at our l1 and the rms residual is compared with the free fit's.
Usage: python bethe_log_fit_compare.py [--source helike8.tex]. Output: bethe_log_fit_compare_output.txt.
"""

import argparse
import re

import numpy as np

# Hand transcription of YP10 Table tab:bethelog, column 2^3S, rows Z = 2..12 (digits only).
HAND = {2: "2.97774245929", 3: "2.97385170992", 4: "2.97173557890", 5: "2.97042496490", 6: "2.9695370719",
        7: "2.968896814", 8: "2.968413645", 9: "2.968036227", 10: "2.967733341", 11: "2.96748493", 12: "2.96727754"}
C0 = 2.96497759  # YP10 row c_0 (hydrogen theory); bethe_log_1z_range_output.txt gives 2.9649775913
C1_YP10 = 0.02775943
L1_OURS = 0.0277583  # bethe_log_1z_range_output.txt ([-6, 28], sub = 3), rounded; u = 2e-7 (NOTES 4g)


def mechanical(path):
    lines = open(path, encoding="utf-8").read().splitlines()
    start = next(i for i, ln in enumerate(lines) if "label{tab:bethelog}" in ln)
    out = {}
    for ln in lines[start:start + 40]:
        cells = [c.strip() for c in ln.split("&")]
        if len(cells) < 6 or not re.fullmatch(r"\d+", cells[0]):
            continue
        z = int(cells[0])
        if z in out or not 2 <= z <= 12:
            continue
        cell = cells[3]
        cell = re.sub(r"\(\d+\)", "", cell).replace("\\,", "").replace("x", "").strip()
        out[z] = cell
    return out


def fits(data, c0, c1_fixed=None):
    rows = []
    for zmin in (2, 3, 4):
        zs = np.array([z for z in sorted(data) if z >= zmin], dtype=float)
        y = np.array([float(data[int(z)]) for z in zs]) - c0
        for n in range(3, 8):
            if n >= len(zs):
                continue
            if c1_fixed is None:
                A = np.array([[z ** -k for k in range(1, n + 1)] for z in zs])
                coef, *_ = np.linalg.lstsq(A, y, rcond=None)
                res = y - A @ coef
                rows.append((zmin, n, coef[0], np.sqrt(np.mean(res ** 2))))
            else:
                y2 = y - c1_fixed / zs
                A = np.array([[z ** -k for k in range(2, n + 1)] for z in zs])
                coef, *_ = np.linalg.lstsq(A, y2, rcond=None)
                res = y2 - A @ coef
                rows.append((zmin, n, c1_fixed, np.sqrt(np.mean(res ** 2))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source")
    args = ap.parse_args()
    print("H2 run 7: fits of YP10's ln(k0/Z^2) for 2^3S (Table tab:bethelog), c0 fixed, against our l1 (D-003)")
    if args.source:
        mech = mechanical(args.source)
        diff = [z for z in HAND if mech.get(z) != HAND[z]]
        print(f"mechanical reading of {args.source}: {len(mech)} rows; rows differing from the hand transcription: "
              f"{diff if diff else 'none'}")
    free = fits(HAND, C0)
    print("free c1 (Zmin, number of terms n, c1, rms residual):")
    for zmin, n, c1, rms in free:
        print(f"  Zmin={zmin} n={n}: c1 = {c1:.8f}  rms = {rms:.1e}")
    c1s = [r[2] for r in free]
    print(f"spread of the fitted c1: {min(c1s):.8f} .. {max(c1s):.8f} (median {np.median(c1s):.8f}); "
          f"YP10 prints {C1_YP10}; ours {L1_OURS}")
    print("c1 fixed at ours (same fits otherwise): rms residual, and the free fit's for comparison:")
    fixed = fits(HAND, C0, L1_OURS)
    for (zmin, n, _, rms_f), (_, _, _, rms_free) in zip(fixed, free):
        print(f"  Zmin={zmin} n={n}: rms fixed {rms_f:.1e}  free {rms_free:.1e}")


if __name__ == "__main__":
    main()
