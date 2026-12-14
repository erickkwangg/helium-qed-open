"""H2 run 6: c0^(7,0) and c1^(7,0) for 2^3S against YPP23 Table 2, CONDITIONAL on the published beta_L(Z) (D-003).

Exploratory. c1_70_assembly.py (this run) gives, from our own values, c0 and c1 of YPP23 eq:4 up to the relativistic
Bethe logarithm beta_L (and S_FS, which is O(Z^4) for 2^3S: judgment stated there):
  c0 = K0 + CB0 beta_L0,   c1 = K1 + C1B0 beta_L0 + C1B1 beta_L1     (beta_L(Z) = beta_L0 + beta_L1/Z + ...).
beta_L is not computed in this project yet. YPP23 (line 311) takes it from Ref. yerokhin:22:bethe = Yerokhin, Patkos &
Pachucki, Eur. Phys. J. D 76 (2022) = arXiv:2207.04722 (v1, e-print SHA-256 49f75019...1d69096, bethelog_helike3.tex
SHA-256 324cd37b...beca45, downloaded 2026-12-14). Its Table `tab:S` (lines 624-655) and `tab:P` (lines 659-690) list
beta_L for Z = 2...12 (this work's rows; the second Z = 2 row is an older reference value and is not used) and the
Z -> infinity limit: the fitted value and the analytic hydrogenic value from its Refs. jentschura:03:prl and
jentschura:05:sese (-27.381 138 for 2^3S, -27.341 771 for 2^3P). The same paper (lines 709-716) defines
beta_L = [E_L + log terms] / (Z^3 <sum_a delta^3(r_a)>), which matches YPP23's term Z^3 beta_L Q1/(2 pi) with
Q1 = 4 pi <delta^3(r1)> (2 Z^3 beta_L <delta^3(r1)> = Z^3 beta_L <sum_a delta^3(r_a)>).

This script:
  1. hand transcription of the beta_L columns (below) and, with --source bethelog_helike3.tex, a mechanical reading
     of the same table rows (must agree exactly; no blind checker yet);
  2. beta_L1 from fits beta_L(Z) = beta_L0 + sum_{k=1..K} b_k / Z^k to the Z = Zmin...12 values with beta_L0 fixed to
     the analytic limit (K = 2...5, Zmin = 2, 3, 4): an ESTIMATE, its spread over the fit forms is stated;
  3. c0 for 2^3S with the analytic beta_L0 against Table 2's c0 = -11.324577 (YPP23 eq:27, analytic): a check of every
     exact leading-order input of eq:4 at once (the analogue of run 4's c0^(7,1) check);
  4. c1 for 2^3S with that beta_L0 and the fitted beta_L1 against Table 2's c1 = 0.3211(4): CONDITIONAL on the
     published beta_L(Z) (not computed by us). For 2^3P the centroid is printed but not compared (S_FS_1 and the
     J-dependent non-log terms are missing; NOTES 6 (c')).
Inputs from committed outputs only (c1_70_assembly_output.txt; the S5/S6-checked YPP23 Table 2 CSV).
"""

import argparse
import csv
import hashlib
import itertools
import pathlib
import re

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CSV = HERE.parents[1] / "allorder-crosscheck" / "data" / "YPP23_table2_malpha7_coefficients.csv"
RBL22_TEX_SHA256 = "324cd37b4daa5d15d2180223e5905550198d2f88dddb11f4d42113cbebbeca45"

# arXiv:2207.04722v1, Table tab:S and tab:P, column beta_L ("this work" rows), hand transcription: (value, printed u)
BETA_L = {
    "3S": {2: (-26.96937, 2e-5), 3: (-27.06348, 2e-5), 4: (-27.12756, 2e-5), 5: (-27.17105, 2e-5),
           6: (-27.20208, 2e-5), 7: (-27.22524, 2e-5), 8: (-27.24314, 2e-5), 9: (-27.25738, 3e-5),
           10: (-27.26898, 4e-5), 11: (-27.27859, 4e-5), 12: (-27.28677, 5e-5)},
    "3P": {2: (-26.99768, 25e-5), 3: (-27.03994, 20e-5), 4: (-27.08508, 20e-5), 5: (-27.12109, 20e-5),
           6: (-27.14911, 20e-5), 7: (-27.17110, 20e-5), 8: (-27.18874, 20e-5), 9: (-27.20321, 20e-5),
           10: (-27.21520, 20e-5), 11: (-27.22529, 20e-5), 12: (-27.23388, 20e-5)},
}
BETA_INF = {"3S": {"fit": (-27.3814, 6e-4), "analytic": -27.381138},
            "3P": {"fit": (-27.3408, 30e-4), "analytic": -27.341771}}
TABLE_LINES = {"3S": (624, 655), "3P": (659, 690)}


def parse_value(field):
    """'-26.969\\,37\\,(2)' -> (-26.96937, 2e-5); no '(..)' -> (value, None)."""
    f = field.replace(r"\,", "").strip()
    m = re.fullmatch(r"(-?\d+)\.(\d+)(?:\((\d+)\))?", f)
    if not m:
        raise ValueError(field)
    ip, dp, un = m.groups()
    return float(f"{ip}.{dp}"), (int(un) / 10 ** len(dp) if un else None)


def mechanical_reading(path):
    data = pathlib.Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != RBL22_TEX_SHA256:
        raise SystemExit("bethelog_helike3.tex: SHA-256 mismatch")
    lines = data.decode("utf-8").splitlines()
    out = {}
    for st, (a, b) in TABLE_LINES.items():
        block = lines[a - 1:b]
        rows, inf = {}, []
        for ln in block:
            cells = [c.strip() for c in ln.split(r"\\")[0].split("&")]
            if len(cells) < 5:
                continue
            head = cells[0]
            if re.fullmatch(r"\d+", head) and int(head) not in rows:  # first row per Z = this work
                rows[int(head)] = parse_value(cells[4])
            elif head == r"$\infty$" or (head == "" and inf):
                inf.append(parse_value(cells[4])[0] if cells[4] else None)
        out[st] = (rows, inf)
    return out


def published_c(column):
    with open(CSV, newline="") as fh:
        rows = {(r["row"], r["column"]): r for r in csv.DictReader(fh)}
    c0, c1 = rows[("c_0", column)], rows[("c_1", column)]
    return float(c0["value"]), c0["printed"], float(c1["value"]), float(c1["uncertainty"]), c1["printed"]


def assembly():
    out = {}
    for line in (HERE / "c1_70_assembly_output.txt").read_text().splitlines():
        if line.startswith("  RESULT "):
            p = line.split()
            out[p[1]] = {p[i]: float(p[i + 1]) for i in range(2, len(p), 2)}
    return out


def fits(st):
    """beta_L1 from polynomial fits in 1/Z with beta_L0 fixed (analytic): {(K, Zmin): (b1, rms residual)}."""
    b0 = BETA_INF[st]["analytic"]
    res = {}
    for K, zmin in itertools.product((2, 3, 4, 5), (2, 3, 4)):
        zs = [z for z in sorted(BETA_L[st]) if z >= zmin]
        if len(zs) < K + 3:
            continue
        x = np.array([1.0 / z for z in zs])
        y = np.array([BETA_L[st][z][0] - b0 for z in zs])
        A = np.vstack([x**k for k in range(1, K + 1)]).T
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        res[(K, zmin)] = (coef[0], float(np.sqrt(np.mean((A @ coef - y) ** 2))))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", help="arXiv:2207.04722v1 bethelog_helike3.tex, for the mechanical reading")
    args = ap.parse_args()
    print("H2 run 6: c0, c1 of E^(7,0) for 2^3S against YPP23 Table 2, CONDITIONAL on the published beta_L(Z)")
    print("(arXiv:2207.04722v1 Tables tab:S, tab:P). Exploratory (D-003). Fitted numbers are ESTIMATES.")
    if args.source:
        mech = mechanical_reading(args.source)
        ok = True
        for st in BETA_L:
            rows, inf = mech[st]
            same = rows == {z: (v, u) for z, (v, u) in BETA_L[st].items()}
            same_inf = inf[:2] == [BETA_INF[st]["fit"][0], BETA_INF[st]["analytic"]]
            ok &= same and same_inf
            print(f"1. mechanical reading of tab:{st[1]} (beta_L column, Z = 2...12 and the two Z -> inf values) equals "
                  f"the hand transcription: {same and same_inf}")
        assert ok
    else:
        print("1. mechanical reading skipped (pass --source bethelog_helike3.tex)")
    A = assembly()
    for st in ("3S", "3P"):
        f = fits(st)
        b1s = np.array([v[0] for v in f.values()])
        b1 = float(np.median(b1s))
        ub1 = float(b1s.max() - b1s.min())
        b0 = BETA_INF[st]["analytic"]
        print(f"2. {st}: beta_L1 from {len(f)} fits (beta_L0 = {b0} fixed):")
        for (K, zmin), (v, rms) in sorted(f.items()):
            print(f"     K = {K}, Z = {zmin}..12: beta_L1 = {v:.5f} (rms residual {rms:.1e})")
        print(f"   beta_L1 = {b1:.4f}, spread of the fits {ub1:.4f} (an ESTIMATE; median and full spread)")
        a = A[st]
        c0 = a["K0"] + a["CB0"] * b0
        c1 = a["K1"] + a["C1B0"] * b0 + a["C1B1"] * b1
        uc1 = a["U1"] + abs(a["C1B1"]) * ub1
        if st == "3S":
            p0, p0s, p1, pu1, p1s = published_c("2^3S E(7,0)/Z^6")
            print(f"3. 2^3S c0^(7,0) = K0 + (9/(8 pi)) beta_L0 = {c0:.7f}; YPP23 Table 2 (analytic, eq:27): {p0s};"
                  f" difference {c0 - p0:+.1e} (the printed precision is 1e-6)")
            d = c1 - p1
            print(f"4. 2^3S c1^(7,0) = {c1:.5f} (u = {uc1:.1e}: our known part {a['U1']:.0e} + the beta_L1 fit spread);"
                  f" YPP23 Table 2: {p1s}; difference {d:+.1e}; |d| <= u + u_pub = {uc1 + pu1:.1e}: {abs(d) <= uc1 + pu1}")
            print("   CONDITIONAL on the published beta_L(Z); S_FS = 0 for 2^3S (judgment, c1_70_assembly.py).")
        else:
            print(f"3'. 2^3P centroid: c0^(7,0) = {c0:.7f} + 2 S_FS_0; c1^(7,0) = {c1:.5f} (u = {uc1:.1e}) + 2 S_FS_1"
                  " (not compared: S_FS and the J-dependent non-log terms are missing)")
        print(f"  RESULT {st} c0_cond {c0:.10f} c1_cond {c1:.8f} u {uc1:.3e} betaL1 {b1:.6f} ubetaL1 {ub1:.3e}")


if __name__ == "__main__":
    main()
