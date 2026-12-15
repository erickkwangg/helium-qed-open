#!/usr/bin/env python3
"""Task N6c, run 2: compare the checker's hydrogenic low-excitation test (n6c_lowenergy_test.json, committed and pushed
in 2f027e4 before this script was written) with claim P-065(a) and (c) (CLAIMS.md as of c75d11b), typed in by the checker.

P-065 normalizes per unit 1s contact density: its sum[8 f(2s) - f(1s)] w^3 is 8 times this checker's D3(2s vs 1s).
Its partial sums "to w = 10^3 ... 10^7" are recomputed here with the checker's spectra (the definitions of
n6c_lowenergy_test.py, executed unchanged up to its part B), reading "w" as the excitation energy in hartree (Z = 1).
Output: n6c_compare_le_output.txt, n6c_compare_le.json. Exploratory (D-010).
"""

import contextlib
import io
import json
import pathlib

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
OUT, ROWS = [], []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


def row(item, theirs, mine, tol, note=""):
    ok = abs(mine - theirs) <= tol
    ROWS.append({"claim": "P-065", "item": item, "claim_value": theirs, "checker_value": mine, "tol": tol,
                 "agree": bool(ok), "note": note})
    say(f"  P-065 {item:60s} claim {theirs:+.13g}  checker {mine:+.13g}  |diff| {abs(mine - theirs):.1e}"
        f"  tol {tol:.1e}  {'AGREE' if ok else 'DIFFER'} {note}")


le = json.loads((HERE / "n6c_lowenergy_test.json").read_text())
say("N6c run 2: comparison of the hydrogenic low-excitation test with claim P-065")
row("(a) (8/3)(5/4 - 2 ln 2) = 8 x D3(2s vs 1s), exact", -0.363451629653, float(8 * (mp.mpf(5) / 12 - mp.mpf(2) / 3 * mp.log(2))), 0.5e-12)
row("(c) the same from the exact spectra (claim: extrapolated)", -0.363451629652, 8 * le["D3_spectra"], 0.5e-12 + 7e-13)

src = (HERE / "n6c_lowenergy_test.py").read_text().split("\n")
cut = next(i for i, ln in enumerate(src) if ln.startswith('say("  sum rules of the 2s spectrum'))
ns = {"__file__": str(HERE / "n6c_lowenergy_test.py"), "__name__": "n6c_prefix"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile("\n".join(src[:cut]), "n6c_lowenergy_test.py", "exec"), ns)
mp.mp.dps = 30


def partial(fn, wn, nmin, dfdw, w0, lam):
    """sum over excitation energies w < lam of f w^3 (all discrete levels lie below lam here)."""
    disc = ns["disc_sum"](fn, wn, nmin, 3)
    ylo, yhi = -mp.mpf(60), mp.log(lam - w0)
    edges = [ylo] + [mp.mpf(e) for e in (-20, -8, -3, -1, 0, 1, 3, 6, 10) if ylo < e < yhi] + [yhi]
    cont = mp.quad(lambda y: dfdw(w0 + mp.e ** y) * (w0 + mp.e ** y) ** 3 * mp.e ** y, edges)
    return disc + cont


vals = {}
for lam, theirs in ((10**3, -0.3318), (10**7, -0.3631)):
    s2 = partial(ns["f2"], ns["w2"], 3, ns["dfdw2"], mp.mpf(1) / 8, mp.mpf(lam))
    s1 = partial(ns["f1"], ns["w1"], 2, ns["dfdw1"], mp.mpf(1) / 2, mp.mpf(lam))
    vals[lam] = (float(8 * s2), float(s1))
    row(f"(c) partial sum of [8 f(2s) - f(1s)] w^3 to w = 1e{len(str(lam)) - 1}", theirs, float(8 * s2 - s1), 0.5e-4)
row("(c) 'each sum alone' at w = 1e7 (7552): 1s", 7552, vals[10**7][1], 0.5, "(reading: the 1s sum to w = 1e7)")
row("(c) 'each sum alone' at w = 1e7 (7552): 8 x 2s", 7552, vals[10**7][0], 0.5)

n_ag = sum(r_["agree"] for r_ in ROWS)
say(f"Summary: {n_ag} of {len(ROWS)} rows agree.")
(HERE / "n6c_compare_le.json").write_text(json.dumps({"rows": ROWS, "partial_sums": {str(k): v for k, v in vals.items()}},
                                                     indent=1))
(HERE / "n6c_compare_le_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_compare_le.json and n6c_compare_le_output.txt")
