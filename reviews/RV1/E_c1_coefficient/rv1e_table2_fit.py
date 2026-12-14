"""RV1 area E (reviewer's own code): how well does YPP23's own Table 2 (Z = 2..12) pin c1^(7,1)(2^3S)?

YPP23 (arXiv:2211.17062v1, helike_ma7_4.tex, Table tab:ma7) prints E^(7,1)/Z^6 for Z = 2..12 to six decimals
and c1 = -0.48289(4) from a fit to c0 + c1/Z + c2/Z^2 + ... . The project's direct value is -0.482877.
This script reads the table mechanically from the LaTeX and fits it in several ways, with c0 fixed at the
analytic hydrogenic value. All fitted numbers are ESTIMATES (least squares; the spread over fit choices is
the only uncertainty measure).  Usage: python -I rv1e_table2_fit.py <helike_ma7_4.tex>
"""
import re
import sys
import numpy as np
import mpmath as mp

lines = open(sys.argv[1], encoding="utf-8").read().splitlines()
i0 = next(i for i, l in enumerate(lines) if r"\label{tab:ma7}" in l)
rows = {}
rows_p = {}
for l in lines[i0:i0 + 60]:
    m = re.match(r"\s*(\d+)\s*&(.*)", l)
    if not m:
        continue
    cells = [c.strip() for c in m.group(2).replace(r"\\", "").split("&")]
    z = int(m.group(1))
    val = lambda c: float(re.sub(r"\\,|\(.*?\)|\s", "", c))
    rows[z] = (val(cells[0]), val(cells[1]))          # 2^3S: E(7,2)/Z^6, E(7,1)/Z^6
    if len(cells) >= 7 and cells[4] and cells[6]:
        rows_p[z] = (val(cells[4]), val(cells[6]))    # 2^3P_0 and 2^3P_2: E(7,1)/Z^6
zs = sorted(rows)
print("YPP23 Table 2, 2^3S, read mechanically: Z, E(7,2)/Z^6, E(7,1)/Z^6")
for z in zs:
    print(f"  {z:2d}  {rows[z][0]: .6f}  {rows[z][1]: .6f}")
assert zs == list(range(2, 13))

mp.mp.dps = 30
c0_71 = float(((mp.mpf(28) / 3 * mp.log(2) - mp.mpf(21) / 20 - mp.mpf(2) / 15)
               + (mp.mpf(16) / 3 * mp.log(2) + mp.mpf(67) / 30 - mp.mpf(2) / 15) / 8) / mp.pi)
c0_72 = float(-9 / (8 * mp.pi))
OURS = {"71": -0.482877, "72": 0.211484 / float(mp.pi)}      # project's direct c1^(7,1); c1^(7,2) = -delta_1/pi (Drake)
print(f"\nanalytic c0^(7,1) = {c0_71:.9f}, c0^(7,2) = {c0_72:.9f}")


def fit(col, c0, zmin, nfree, fix_c1=None):
    z = np.array([zz for zz in zs if zz >= zmin], float)
    y = np.array([rows[int(zz)][col] for zz in z]) - c0
    first = 1 if fix_c1 is None else 2
    if fix_c1 is not None:
        y = y - fix_c1 / z
    A = np.stack([z ** (-k) for k in range(first, first + nfree)], axis=1)
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ coef
    return coef, float(np.sqrt(np.mean(res ** 2))), float(np.max(np.abs(res))), len(z)


for col, tag, c0 in ((1, "71", c0_71), (0, "72", c0_72)):
    print(f"\n=== E^(7,{tag[1]})/Z^6: fits with c0 fixed; table rounding is 5e-7 (rms of a uniform +-5e-7 error: 2.9e-7)")
    print("  c1 FREE:   zmin  n_free  c1            rms residual  max residual  points")
    c1s = []
    for zmin in (2, 3, 4):
        for nfree in (4, 5, 6, 7):
            coef, rms, mx, npts = fit(col, c0, zmin, nfree)
            if npts - nfree < 2:
                continue
            c1s.append(coef[0])
            print(f"             {zmin:3d}   {nfree:3d}    {coef[0]: .7f}   {rms:.2e}      {mx:.2e}     {npts}")
    print(f"  spread of free-c1 fits: {min(c1s):.6f} ... {max(c1s):.6f}; median {np.median(c1s):.6f}")
    print(f"  c1 FIXED at the direct value {OURS[tag]:.6f}:  zmin  n_free  c2          rms residual  max residual")
    for zmin in (2, 3, 4):
        for nfree in (3, 4, 5, 6):
            coef, rms, mx, npts = fit(col, c0, zmin, nfree, fix_c1=OURS[tag])
            if npts - nfree < 2:
                continue
            print(f"             {zmin:3d}   {nfree:3d}    {coef[0]: .5f}   {rms:.2e}      {mx:.2e}")
# ---- 2^3P_0 and 2^3P_2 (Z = 2..10 only) ----------------------------------------------------------------
A61_1S = mp.mpf(28) / 3 * mp.log(2) - mp.mpf(21) / 20 - mp.mpf(2) / 15
c0_p = {"2^3P_0": float((A61_1S + mp.mpf(103) / 180 / 8) / mp.pi), "2^3P_2": float((A61_1S + mp.mpf(29) / 90 / 8) / mp.pi)}
ours_p = {"2^3P_0": -0.368020, "2^3P_2": -0.255674}          # project, fs_log_result_output.txt / NOTES 4e
print("\n=== 2^3P_0 and 2^3P_2, E^(7,1)/Z^6, Z = 2..10 (YPP23 Table 2), c0 fixed at the hydrogenic value")
print("    (A61(2p1/2) = 103/180, A61(2p3/2) = 29/90: reviewer's recollection of the hydrogen literature, confirmed")
print("     here only by reproducing Table 2's printed c0 = 1.705367 and 1.695420)")
zs_all = zs
for col, name in ((0, "2^3P_0"), (1, "2^3P_2")):
    zs = sorted(rows_p)
    rows = {z: (None, rows_p[z][col]) for z in zs}
    print(f"  {name}: c0 = {c0_p[name]:.7f}; table Z = {zs[0]}..{zs[-1]}")
    c1s = []
    for zmin in (2, 3):
        for nfree in (4, 5, 6):
            coef, rms, mx, npts = fit(1, c0_p[name], zmin, nfree)
            if npts - nfree < 2:
                continue
            c1s.append(coef[0])
            cf, rmsf, mxf, _ = fit(1, c0_p[name], zmin, nfree - 1, fix_c1=ours_p[name])
            print(f"     zmin {zmin} n_free {nfree}: c1 free {coef[0]: .6f} (rms {rms:.1e});  c1 fixed at the project's {ours_p[name]}: rms {rmsf:.1e}")
    print(f"     free-c1 fits: {min(c1s):.6f} ... {max(c1s):.6f}; project {ours_p[name]}; YPP23 prints {'-0.36803(5)' if col == 0 else '-0.25568(5)'}")
print("\nReading: if fits with c1 fixed at the direct value leave residuals at the rounding level (about 3e-7 rms),")
print("the table is consistent with the direct value; the spread of the free fits shows how well the table alone pins c1.")
