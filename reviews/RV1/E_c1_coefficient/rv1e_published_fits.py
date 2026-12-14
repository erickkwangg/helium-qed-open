"""RV1 area E (reviewer's own code): what do the PUBLISHED tables say about two 1/Z coefficients the project uses?

(A) beta_L (relativistic Bethe logarithm), 2^3S: arXiv:2207.04722v1, bethelog_helike3.tex, Table tab:S,
    column beta_L, Z = 2..12, analytic Z -> infinity value -27.381138. The project takes beta_L1 = 1.1901 with
    spread 0.027 from 12 unweighted fits (c1_70_compare.py). Here: reviewer's own mechanical reading and fits,
    unweighted and weighted by the printed uncertainties.
(B) nonrelativistic Bethe logarithm ln(k0/Z^2), 2^3S: arXiv:1001.0406v2, helike8.tex, Table tab:bethelog.
    YP10 prints fitted c1 = 0.02775943; the project's direct value is 0.0277583 (u 2e-7). Here: (1) do the
    PRINTED coefficients c0..c4 reproduce the printed table? (2) fits with c1 free, fixed at YP10's value and
    fixed at the project's value.
All fitted numbers are ESTIMATES. Usage: python -I rv1e_published_fits.py <bethelog_helike3.tex> <helike8.tex>
"""
import re
import sys
import numpy as np

np.set_printoptions(linewidth=200)


def num(cell):
    """'-26.969\\,37\\,(2)' -> (value, uncertainty in the last digit's unit)"""
    s = cell.replace(r"\,", "").replace("x", "").replace(" ", "")
    m = re.match(r"^(-?\d+\.\d+)(?:\((\d+)\))?$", s)
    if not m:
        return None
    v = m.group(1)
    u = float(m.group(2)) * 10.0 ** (-len(v.split(".")[1])) if m.group(2) else None
    return float(v), u


def table_rows(path, label, col):
    lines = open(path, encoding="utf-8").read().splitlines()
    i0 = next(i for i, l in enumerate(lines) if label in l)
    out = {}
    for l in lines[i0:i0 + 40]:
        m = re.match(r"\s*(\d+)\s*&(.*)", l)
        if m and int(m.group(1)) not in out:
            cells = [c for c in m.group(2).replace(r"\\", "").split("&")]
            got = num(cells[col])
            if got:
                out[int(m.group(1))] = got
        if "infty" in l or "Coefficients" in l:
            break
    return out


def fit(zs, y, sig, c0, nfree, fix_c1=None):
    z = np.array(zs, float)
    yy = np.array(y) - c0 - (0 if fix_c1 is None else fix_c1 / z)
    first = 1 if fix_c1 is None else 2
    A = np.stack([z ** (-k) for k in range(first, first + nfree)], axis=1)
    w = np.ones_like(z) if sig is None else 1 / np.array(sig)
    coef, *_ = np.linalg.lstsq(A * w[:, None], yy * w, rcond=None)
    res = yy - A @ coef
    chi2 = float(np.sum((res * w) ** 2)) if sig is not None else float("nan")
    return coef, float(np.sqrt(np.mean(res ** 2))), chi2, len(z) - nfree


# ---------------------------------------------------------------- (A) beta_L
bl = table_rows(sys.argv[1], r"\label{tab:S}", 3)
assert sorted(bl) == list(range(2, 13)), sorted(bl)
print("(A) beta_L(2^3S), arXiv:2207.04722v1 Table tab:S, read mechanically:")
print("    " + ", ".join(f"Z={z}: {bl[z][0]:.5f}({bl[z][1]:.0e})" for z in sorted(bl)))
B0 = -27.381138
print(f"    beta_L0 = {B0} (analytic, same table, last row)")
print("    fits beta_L = beta_L0 + b1/Z + ... + bK/Z^K   (w = weighted by the printed uncertainties)")
print("      Zmin  K   b1 (unweighted)  rms        b1 (weighted)   chi2/dof")
good = []
for zmin in (2, 3, 4):
    zs = [z for z in sorted(bl) if z >= zmin]
    y = [bl[z][0] for z in zs]
    sig = [bl[z][1] for z in zs]
    for K in (2, 3, 4, 5):
        cu, rmsu, _, dof = fit(zs, y, None, B0, K)
        cw, _, chi2, _ = fit(zs, y, sig, B0, K)
        flag = ""
        if chi2 / dof < 2.0 and dof >= 4:
            good.append(cw[0])
            flag = "  <- acceptable (chi2/dof < 2, dof >= 4)"
        print(f"      {zmin:3d}  {K:2d}   {cu[0]:.5f}        {rmsu:.1e}    {cw[0]:.5f}        {chi2 / dof:8.2f}{flag}")
print(f"    acceptable weighted fits: b1 = {min(good):.4f} ... {max(good):.4f} (n = {len(good)}); all 12 unweighted fits: project's 1.1735 ... 1.2004")
K1, C1B0, C1B1 = -1.948447418, -0.06731727957, 0.3580986220      # project: c1_70_assembly_output.txt
print("    project's assembly (c1_70_assembly_output.txt): c1^(7,0) = K1 + C1B0*beta_L0 + C1B1*beta_L1 with")
print(f"      K1 = {K1}, C1B0*beta_L0 = {C1B0 * B0:+.6f}, so the part that does not need the beta_L table is {K1 + C1B0 * B0:+.6f}")
for b1 in (min(good), float(np.median(good)), max(good), 1.1901):
    print(f"      beta_L1 = {b1:.4f}: beta_L1 term = {C1B1 * b1:+.5f}; c1^(7,0) = {K1 + C1B0 * B0 + C1B1 * b1:+.5f}   (YPP23 Table 2: 0.3211(4))")
print(f"    YPP23's 0.3211(4) minus the non-table part needs beta_L1 = {(0.3211 - K1 - C1B0 * B0) / C1B1:.4f} +- {0.0004 / C1B1:.4f}")

# ---------------------------------------------------------------- (B) ln(k0/Z^2)
bk = table_rows(sys.argv[2], r"\label{tab:bethelog}", 2)
assert sorted(bk) == list(range(2, 13)), sorted(bk)
print()
print("(B) ln(k0/Z^2)(2^3S), arXiv:1001.0406v2 Table tab:bethelog, read mechanically (first row of each Z):")
for z in sorted(bk):
    print(f"    Z={z:2d}: {bk[z][0]:.11f} ({bk[z][1]:.0e})")
C = [2.96497759, 0.02775943, -0.00142395, -0.00596856, 0.00011995]      # printed c0..c4 (same table, 2^3S column)
zs = sorted(bk)
y = [bk[z][0] for z in zs]
sig = [bk[z][1] for z in zs]
print("  (1) printed expansion c0 + c1/Z + ... + c4/Z^4 minus the printed table value, in units of the printed uncertainty:")
for z in zs:
    model = sum(c / z ** k for k, c in enumerate(C))
    print(f"      Z={z:2d}: model - table = {model - bk[z][0]:+.2e}  = {(model - bk[z][0]) / bk[z][1]:+9.1f} sigma")
print("      (c0 is printed to 8 decimals, so an offset below 5e-9 is rounding of c0)")
c0 = 2.964977593          # hydrogenic limit [ln k0(1s) + ln k0(2s)/8]/(1 + 1/8); value used = printed c0 with one more digit from the fit below
print("  (2) weighted fits, c0 FREE (so that its 9th decimal does not bias c1): c1, c0, chi2/dof")
for zmin in (2, 3, 4):
    zz = [z for z in zs if z >= zmin]
    yy = [bk[z][0] for z in zz]
    ss = [bk[z][1] for z in zz]
    for K in (5, 6, 7):
        z = np.array(zz, float)
        A = np.stack([z ** (-k) for k in range(0, K + 1)], axis=1)
        w = 1 / np.array(ss)
        coef, *_ = np.linalg.lstsq(A * w[:, None], np.array(yy) * w, rcond=None)
        res = (np.array(yy) - A @ coef) * w
        dof = len(zz) - (K + 1)
        if dof >= 1:
            print(f"      Zmin={zmin} K={K}: c1 = {coef[1]:.8f}  c0 = {coef[0]:.9f}  chi2/dof = {np.sum(res**2) / dof:10.2f}")
print("  (3) unweighted fits with c0 = 2.96497759 fixed (the printed value): rms residual with c1 free / fixed at YP10 / fixed at project")
print("      Zmin  n   c1 free      rms free   rms c1=0.02775943   rms c1=0.0277583")
for zmin in (2, 3, 4):
    zz = [z for z in zs if z >= zmin]
    yy = [bk[z][0] for z in zz]
    for n in (4, 5, 6):
        cf, rf, _, _ = fit(zz, yy, None, C[0], n)
        _, r_yp, _, _ = fit(zz, yy, None, C[0], n - 1, fix_c1=0.02775943)
        _, r_pr, _, _ = fit(zz, yy, None, C[0], n - 1, fix_c1=0.0277583)
        print(f"      {zmin:3d}  {n:2d}   {cf[0]:.8f}   {rf:.1e}    {r_yp:.1e}             {r_pr:.1e}")
