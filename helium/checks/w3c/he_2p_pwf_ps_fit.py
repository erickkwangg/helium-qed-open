"""W3c (blind checker), run 78: the large-k terms of the change that run 77's p-steep functions make in P_pwf's delta psi
rows (he_2p_pwf_ps.py's stored rows; NOTES.md section 93). Blind to the lead (section 0). Fits of estimates on finite
bases; no integral over k, no value of E_L1, no QED number.

For one Phi and one channel basis, the rows T_d(k) with delta psi on run 69's set (0) and with psteep_set added (p) give

    W(k) = k [k (T_d,p - T_d,0) - (A1,p - A1,0)],      A1 = A1's delta psi part on Phi directly (he_2p_pwf.a1_direct),

whose limit is the change of the rows' 1/k coefficient (the delta psi part's D) between the two delta psi sets. As in
section 43 (run 32's he_d1_gap.py for 2³S), the basis's own large-k limit differs from the direct A1, which leaves an
offset a k in W; so W is fitted on windows of k >= 100 by least squares with the forms

    D + a k,   D + a k + b sqrt(k),   D + a k + b sqrt(k) + e/sqrt(k),   D + a k + (E + F ln k)/sqrt(k)   (section 43's)

and the offset a is read against the change of the basis gap (limit - direct) that he_2p_pwf_ps.rows stores.

Run:  python helium/checks/w3c/he_2p_pwf_ps_fit.py NAME ...     (NAME: a file of he_2p_pwf_ps_rows/ without .json, e.g.
          r2_w4_dense; output he_2p_pwf_ps_fit_output.txt)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROWS_DIR = os.path.join(HERE, "he_2p_pwf_ps_rows")
WINDOWS = ((100, 3000), (100, 10000), (200, 10000), (300, 30000), (100, 100000))
FORMS = {"D + a k": [lambda k: 1, lambda k: k],
         "D + a k + b sqrt k": [lambda k: 1, lambda k: k, lambda k: mp.sqrt(k)],
         "D + a k + b sqrt k + e/sqrt k": [lambda k: 1, lambda k: k, lambda k: mp.sqrt(k), lambda k: 1 / mp.sqrt(k)],
         "D + a k + (E + F ln k)/sqrt k": [lambda k: 1, lambda k: k, lambda k: 1 / mp.sqrt(k),
                                           lambda k: mp.log(k) / mp.sqrt(k)]}


def load(name):
    with open(os.path.join(ROWS_DIR, name + ".json")) as fh:
        return json.load(fh)


def w_points(r, form, kmin=50):
    """(k, W(k)) for k >= kmin, and the direct A1 change, for delta psi form 'B' or 'A'."""
    da1 = mp.mpf(r["A1 direct"][form + "p"]) - mp.mpf(r["A1 direct"][form + "0"])
    pts = []
    for e in r["rows"]:
        k = mp.mpf(e["k"])
        if k >= kmin:
            d = mp.mpf(e[form + "p"]) - mp.mpf(e[form + "0"])
            pts.append((k, k * (k * d - da1)))
    return da1, pts


def fit(pts, basis):
    """Least squares W = sum_j c_j g_j(k) (normal equations at 30 digits); the coefficients and the largest residual."""
    A = mp.matrix([[g(k) for g in basis] for k, _ in pts])
    y = mp.matrix([w for _, w in pts])
    c = mp.lu_solve(A.T * A, A.T * y)
    res = max(abs(sum(c[j] * basis[j](k) for j in range(len(basis))) - w) for k, w in pts)
    return [c[j] for j in range(len(basis))], res


def table(name, forms=("B", "A")):
    r = load(name)
    out = {"name": name, "channels": r["channels"], "fits": {}}
    gap = {f: (mp.mpf(r["limit"][f + "p"]) - mp.mpf(r["A1 direct"][f + "p"]))
           - (mp.mpf(r["limit"][f + "0"]) - mp.mpf(r["A1 direct"][f + "0"])) for f in forms}
    out["gap change"] = gap
    for f in forms:
        da1, pts = w_points(r, f)
        out["fits"][f] = {"dA1": da1, "W": pts, "by form": {}}
        for fname, basis in FORMS.items():
            for lo, hi in WINDOWS:
                sel = [(k, w) for k, w in pts if lo <= k <= hi]
                if len(sel) > len(basis):
                    out["fits"][f]["by form"][(fname, lo, hi)] = fit(sel, basis)
    return out


def main(names):
    mp.mp.dps = 30
    for name in names:
        t = table(name)
        print(f"{name}: channels {t['channels']}; change of the basis gap (limit - direct) with the p-steep functions: "
              + ", ".join(f"({f}) {mp.nstr(v, 4)}" for f, v in t["gap change"].items()))
        for f, d in t["fits"].items():
            print(f"  ({f}) change of A1's delta psi part (direct) {mp.nstr(d['dA1'], 6)}; W(k) = "
                  + ", ".join(f"{int(k)}: {mp.nstr(w, 4)}" for k, w in d["W"]))
            for (fname, lo, hi), (c, res) in d["by form"].items():
                names_c = ["D", "a", "E", "F"] if "ln k" in fname else ["D", "a", "b", "e"]
                print(f"     {fname:<30} on ({lo}, {hi}): " + ", ".join(f"{n} {mp.nstr(v, 5)}" for n, v in zip(names_c, c))
                      + f"; max residual {mp.nstr(res, 2)}")


if __name__ == "__main__":
    main(sys.argv[1:])
