#!/usr/bin/env python3
"""W5: stage D7 part 4's normalized nS difference (d7_hydrogen_diff.json, pushed in 02f3d96), with stage D7 part 5's
chi0 (d7_matching.json, pushed in 77b68df), against Jentschura, Czarnecki and Pachucki 2005 (JCP05), the source that
PYP21r cites for it. Both inputs were pushed in run 17, long before this script existed.

JCP05 = arXiv:physics/0603123v1, nrqed4.tex (Phys. Rev. A 72, 062102). It is the file task C8 read: the script checks
its SHA-256 against C8's (helium/checks/c8/c8_hydrogenic.py). Eq. (resnS), lines 1191-1206:
  A60(nS) - A60(1S) + [A61(nS) - A61(1S)] ln[(Z alpha)^-2]
    = L(nS) - L(1S) - 16087/5400 + 263/(60 n) - 7583/(5400 n^2) + (163/30)[gamma + Psi(n) - ln n]
      + ln[(Z alpha)^-2/2] {-103/45 + 4/n - 77/(45 n^2) + 4[gamma + Psi(n) - ln n]}.
PYP21r (arXiv:2012.00503v2, lines 1889-1894) cites this as eq. (3.43) of the published paper. That the arXiv label
resnS is the published eq. (3.43) is my reading: it is the normalized nS difference PYP21r describes.
Transcribed once, by me, here: a single reading, which counts as checked only after the blind checker W5c
re-transcribes it. The source-line check below confirms the quoted LaTeX is on the cited lines.

How the two sides are matched (PYP21r lines 1889-1894): the Bethe-logarithm part L(nS) - L(1S) is omitted, and Z is
set to 1 in the logarithm, because PYP21r rescales the Bethe logarithm by alpha^2 where JCP05 rescales it by
(Z alpha)^2. So the logarithm is ln(alpha^-2/2) = L/2, with our L = 2 ln(alpha^-2) - 2 ln 2. Our side is taken at
lambda -> 1; stage D7 part 7 (d7_lambda.py) showed that the total does not depend on lambda. gamma + Psi(n) is the
harmonic number H_(n-1), exactly.

Ours: (pi/Z^6)[n^3 E(nS) - E(1S)] = constant + chi0 x c_chi + L x c_L + ln(lambda) x c_lam, from
d7_hydrogen_diff.json, with chi0 = 1/6 from d7_matching.json (ours: fixed by the matching to F_H).
Rows, for n = 2 to 5: the part without the logarithm, and the coefficient of ln(alpha^-2/2). Exact (SymPy).

Also: chi0 treated as an unknown and solved from JCP05's constant at each n, a second route to chi0 beside the
matching to F_H (stage D7 part 5).

What this adds to run 17: the constant parts and our chi0 against a source other than PYP21r. JCP05's formula is the
same as PYP21r's printed eq. hydrogen:diff, which run 17 compared (compare_d7d.py), and the two papers share an
author, so JCP05 is a second source, not an independent derivation.

  python helium/w5/compare_d7i.py [--sources DIR] > helium/w5/compare_d7i_output.txt   (DIR holds jcp05/, pyp21r/)
"""

import argparse
import hashlib
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
R = sp.Rational
JCP05_FILE = "jcp05/nrqed4.tex"
FRAGMENTS = [
    ("JCP05", 1191, r"\label{resnS}"),
    ("JCP05", 1192, r"\lefteqn{A_{60}(nS) - A_{60}(1S) +"),
    ("JCP05", 1193, r"\left[ A_{61}(nS) - A_{61}(1S) \right]"),
    ("JCP05", 1194, r"\ln\left[(Z\alpha)^{-2}\right]}"),
    ("JCP05", 1196, r"& & = {\cal L}(nS_{1/2})"),
    ("JCP05", 1197, r"- {\cal L}(1S_{1/2})"),
    ("JCP05", 1198, r"- \frac{16087}{5400}+\frac{263}{60\,n}-\frac{7583}{5400\,n^2}"),
    ("JCP05", 1200, r"& & + \frac{163}{30}\,[\gamma+\Psi(n)-\ln n]"),
    ("JCP05", 1201, r"+ \ln\left[\half (Z\,\alpha)^{-2}\right]"),
    ("JCP05", 1204, r"-\frac{103}{45}+\frac{4}{n}-\frac{77}{45n^2}"),
    ("JCP05", 1205, r"+4\left[\gamma+\Psi(n)-\ln n\right]\right\}."),
    ("JCP05", 1208, r"Here, $\Psi(x) = \Gamma'(x)/\Gamma(x)$"),
    ("PYP21r", 1889, r"This result agrees with Eq.~(3.43) of Ref.~\cite{jentschura:05:sese} (with the Bethe-logarithm"),
    ("PYP21r", 1890, r"part omitted and with $Z$ set to 1), which indicates consistency of the derived formulas with the"),
    ("PYP21r", 1893, r"Eq.~(\ref{21}) we define the Bethe logarithm to be rescaled by a factor of $\alpha^2$, whereas in"),
    ("PYP21r", 1894, r"Ref.~\cite{jentschura:05:sese} it was rescaled by a factor of $(Z\alpha)^2$."),
]
FILES = {"JCP05": JCP05_FILE, "PYP21r": "pyp21r/hela7rad_corrected2.tex"}


def c8_sha256():
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
    import c8_hydrogenic as c8  # noqa: E402
    return c8.SOURCES["JCP05"][2]


def check_sources(src):
    texts = {k: (pathlib.Path(src) / v).read_text(errors="replace").splitlines() for k, v in FILES.items()}
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(key, line) for key, line, frag in FRAGMENTS if squash(frag) not in squash(texts[key][line - 1])]


def jcp05(n):
    """JCP05 eq. (resnS) without L(nS) - L(1S): (constant part, coefficient of ln[(Z alpha)^-2/2])."""
    h = sp.harmonic(n - 1) - sp.log(n)          # gamma + Psi(n) - ln n
    const = -R(16087, 5400) + R(263, 60) / n - R(7583, 5400) / n**2 + R(163, 30) * h
    logc = -R(103, 45) + R(4) / n - R(77, 45) / n**2 + 4 * h
    return sp.expand(const), sp.expand(logc)


def same(a, b):
    return sp.simplify(sp.expand_log(sp.expand(a - b), force=True)) == 0


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args(argv)
    out = []
    w = out.append
    w("W5: stage D7 part 4's normalized nS difference, with our chi0, against JCP05 eq. (resnS) (PYP21r's 'eq. (3.43)')")
    w("")
    if args.sources:
        missing = check_sources(args.sources)
        w(f"[sources] {len(FRAGMENTS) - len(missing)} of {len(FRAGMENTS)} cited fragments found on their lines"
          + (f"; MISSING {missing}" if missing else ""))
        sha = hashlib.sha256((pathlib.Path(args.sources) / JCP05_FILE).read_bytes()).hexdigest()
        ref = c8_sha256()
        w(f"[sources] {JCP05_FILE} SHA-256 {sha}; equals task C8's recorded hash: {sha == ref}")
        w("")
    diff = json.loads((HERE / "d7_hydrogen_diff.json").read_text())
    match = json.loads((HERE / "d7_matching.json").read_text())
    chi0 = sp.sympify(match["chi0"])
    w(f"Ours: d7_hydrogen_diff.json (stage D7 part 4) with chi0 = {chi0} from d7_matching.json (stage D7 part 5), "
      "lambda -> 1; the logarithm ln(alpha^-2/2) = L/2.")
    w("JCP05: without L(nS) - L(1S), Z = 1 in the logarithm (PYP21r lines 1889-1894); gamma + Psi(n) = H_(n-1).")
    w("")
    w("| n | part | ours | JCP05 | equal |")
    w("|---|---|---|---|---|")
    rows = []
    lam_ok = True
    solved = {}
    for n in (2, 3, 4, 5):
        rec = diff["normalized_difference"][f"{n}s"]
        c, cchi, cL, clam = (sp.sympify(rec[k]) for k in ("constant", "chi0", "L", "lnlambda"))
        lam_ok = lam_ok and same(clam, -2 * cL)
        ours_const = sp.expand(c + chi0 * cchi)
        ours_log = sp.expand(2 * cL)               # L = 2 ln(alpha^-2/2)
        j_const, j_log = jcp05(n)
        # chi0 as an unknown: the value that JCP05's constant needs at this n (a second route to chi0, beside the
        # matching to F_H of stage D7 part 5)
        solved[n] = sp.nsimplify(sp.simplify(sp.expand_log((j_const - c) / cchi, force=True)))
        for part, a, b in (("without the logarithm", ours_const, j_const),
                           ("coefficient of ln(alpha^-2/2)", ours_log, j_log)):
            eq = same(a, b)
            rows.append({"n": n, "part": part, "ours": str(a), "JCP05": str(b), "equal": bool(eq)})
            w(f"| {n} | {part} | {a} | {b} | {'yes' if eq else 'NO'} |")
    w("")
    w(f"ours: the ln(lambda) coefficient is -2 x the L coefficient at every n (so lambda enters only through "
      f"L - 2 ln(lambda) = -2 ln(Lambda) - 2 ln 2): {lam_ok}")
    w("chi0 as an unknown, solved from JCP05's constant at each n: "
      + ", ".join(f"n = {n}: {v}" for n, v in solved.items())
      + f"; all equal to our chi0 = {chi0} (from the matching to F_H): {all(v == chi0 for v in solved.values())}")
    n_eq = sum(r["equal"] for r in rows)
    w(f"{n_eq} of {len(rows)} rows equal")
    res = {"compared_with": "JCP05 arXiv:physics/0603123v1 nrqed4.tex eq. (resnS), lines 1191-1206 (PYP21r's "
                            "'eq. (3.43)'), without the Bethe-logarithm part, Z = 1 in the logarithm",
           "transcription": "single reading in this script (not yet re-transcribed blind)",
           "chi0_ours": str(chi0), "rows": rows, "rows_equal": n_eq, "rows_total": len(rows),
           "lnlambda_is_minus_2_L": bool(lam_ok),
           "chi0_solved_from_each_n": {str(n): str(v) for n, v in solved.items()}}
    (HERE / "compare_d7i.json").write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
    print("\n".join(out))
    return 0 if n_eq == len(rows) and lam_ok else 1


if __name__ == "__main__":
    sys.exit(main())
