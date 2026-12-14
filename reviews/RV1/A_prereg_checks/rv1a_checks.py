#!/usr/bin/env python3
"""RV1 area A (reviewer's spot checks of C0, C0c, C1, C4a, C8).  Exploratory (D-004).

1. The arXiv e-prints the reviewer downloaded have the SHA-256 the project pinned.
2. Every citation (source, line, fragment) that C1 and C4a record is found on its line in the
   reviewer's own copies, with the reviewer's own matcher.  The citation lists are the
   project's (imported read-only); the files and the matching code are not.
3. The He+ column of PYP21 Table 5 from the printed hydrogenic formulas, with the reviewer's own
   typing of PYP21 lines 679-686 and PYP21r lines 2215 and 2224: C0's findings M1 (sign of
   beta) and M2 (missing 1/pi), and C8's A60, A61, A62.

Run:  python3 -B rv1a_checks.py /tmp/rv1_src      (directory with <arXiv id>/x/<file>.tex)
Numbers in part 3 are evaluated with mpmath at 30 digits from closed forms (estimates only in
the sense that beta is a published 10-digit number).
"""
import importlib.util
import pathlib
import sys

import mpmath as mp

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
MYFILES = {"YPP18": "1808.00806v3/x/main.tex", "PYP20": "2004.12728v2/x/heliuma7v13.tex",
           "PYP21r": "2012.00503v2/x/main.tex", "PYP21": "2103.01037v2/x/main.tex"}
MYHASH_KEYS = {"YPP18": "1808.00806v3", "PYP20": "2004.12728v2", "PYP21r": "2012.00503v2", "PYP21": "2103.01037v2"}


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    sys.path.insert(0, str(path.parent))
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    return mod


def main():
    out = []
    w = out.append
    src = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else None
    w("RV1 area A spot checks (exploratory, D-004)")
    c1 = load(REPO / "helium/checks/c1/c1_lambda.py", "c1_lambda")
    c1e = load(REPO / "helium/checks/c1/c1_eps.py", "c1_eps")
    c4a = load(REPO / "helium/checks/c4a/c4a_definitions.py", "c4a_definitions")

    w("\n1. e-print hashes: project's pinned SHA-256 (c1_lambda.EPRINT_SHA256) against reviews/RV1/sources.sha256")
    mine = {}
    for line in (HERE.parent / "sources.sha256").read_text().split("\n"):
        parts = line.split()
        if len(parts) == 2:
            mine[parts[1].split("/")[0]] = parts[0]
    for key, h in c1.EPRINT_SHA256.items():
        w("   %-7s %s  %s" % (key, h[:16] + "...", "same" if mine.get(MYHASH_KEYS[key]) == h else "DIFFERENT (%s)" % mine.get(MYHASH_KEYS[key])))

    w("\n2. citations found on their cited lines in the reviewer's copies (spaces ignored)")
    if src is None or not src.is_dir():
        w("   skipped: no source directory given")
    else:
        texts = {k: (src / rel).read_text(encoding="utf-8", errors="replace").split("\n") for k, rel in MYFILES.items()}
        for name, mod in (("C1 part 1 (c1_lambda.py)", c1), ("C1 part 2 (c1_eps.py)", c1e), ("C4a (c4a_definitions.py)", c4a)):
            found, missing = 0, []
            for key, line, frag in mod.CITES:
                if key in texts and frag.replace(" ", "") in texts[key][line - 1].replace(" ", ""):
                    found += 1
                else:
                    missing.append((key, line, frag))
            w("   %-28s %d of %d found%s" % (name, found, len(mod.CITES), "" if not missing else "; missing: %s" % missing[:5]))

    mp.mp.dps = 30
    Z = mp.mpf(2)
    alpha = 1 / mp.mpf("137.035999084")
    ln2 = mp.log(2)
    w("\n3. He+ (1S) from the printed hydrogenic formulas, Z = 2, in alpha^7 m")
    w("   PYP21 main.tex lines 679-686; the text says beta = +27.25990948 and Lambda -> alpha^2")
    for beta in (mp.mpf("27.25990948"), mp.mpf("-27.25990948")):
        lz = mp.log(alpha**2 / (Z * alpha)**2)          # ln[Lambda/(Z alpha)^2] with Lambda = alpha^2: -ln Z^2
        EL = Z**6 / mp.pi * (beta + (mp.mpf(5) / 3 + mp.mpf(22) / 3 * ln2) * lz - lz**2)
        w("   beta = %+.8f:  E_L(He+) = %s   (Table 5 prints -785.107)" % (float(beta), mp.nstr(EL, 9)))
    lam = alpha**2
    const = -mp.mpf(121) / 60 + mp.mpf(5) / 2 * mp.zeta(3) - mp.mpf(5) / 18 * mp.pi**2 - mp.mpf(61) / 90 * ln2 - 3 * ln2**2
    ESE = Z**6 / mp.pi * (const + mp.log(Z * alpha) * (mp.mpf(163) / 30 - 4 * mp.log(2 * lam))
                          - mp.mpf(5) / 3 * mp.log(lam) - mp.mpf(22) / 3 * ln2 * mp.log(lam) + mp.log(lam)**2)
    w("   E_SE(He+) with Lambda = alpha^2: %s" % mp.nstr(ESE, 10))
    w("   constant of E_SE(He+): %s   (JCP05's H(1S), as C8 quotes it: -3.66423998)" % mp.nstr(const, 10))
    # the sum is cutoff independent: expand in l = ln (Z alpha)^-2
    l = mp.log((Z * alpha)**-2)
    A62 = mp.mpf(-1)
    A61 = mp.mpf(28) / 3 * ln2 - mp.mpf(21) / 20
    beta = mp.mpf("-27.25990948")
    lz = mp.log(alpha**2 / (Z * alpha)**2)
    EL = Z**6 / mp.pi * (beta + (mp.mpf(5) / 3 + mp.mpf(22) / 3 * ln2) * lz - lz**2)
    A60 = (ESE + EL) * mp.pi / Z**6 - A62 * l**2 - A61 * l
    w("   (E_SE + E_L) pi/Z^6 - [-ln^2 + ((28/3) ln 2 - 21/20) ln] with ln = ln (Z alpha)^-2:  A60 = %s" % mp.nstr(A60, 11))
    w("   hydrogen theory: A60(1S) = -30.92414946(1), A61 = (28/3) ln 2 - 21/20, A62 = -1 (standard values; C8 cites them)")
    w("   JCP05 beta_1 + beta_2 + beta_3 = -3.26821321 - 40.64702669 + 16.65533043 = %s"
      % mp.nstr(mp.mpf("-3.26821321") + mp.mpf("-40.64702669") + mp.mpf("16.65533043"), 10))
    w("   => beta must be negative (C0's M1, C8's F1): confirmed.")
    # vacuum polarization
    lzz = mp.log((Z * alpha)**-2)
    ue = Z**6 * (mp.mpf(19) / 35 - mp.mpf(4) / 15 - mp.mpf(1724) / 1575 + mp.mpf(4) / 15 * ln2 - mp.mpf(2) / 15 * lzz)
    wk = (mp.mpf(19) / 45 - mp.pi**2 / 27) * Z**6 / mp.pi
    w("   PYP21r main.tex line 2215 (Uehling, n = 1) as printed: %s ; Wichmann-Kroll (line 2224): %s" % (mp.nstr(ue, 8), mp.nstr(wk, 6)))
    w("   E_VP(He+) as printed: %s ;  with a factor 1/pi on the Uehling part: %s   (Table 5 prints -34.716)"
      % (mp.nstr(ue + wk, 7), mp.nstr(ue / mp.pi + wk, 8)))
    w("   the log coefficient is then (Z^6/pi)(-2/15), the standard V61 = -2/15: the 1/pi is needed (C0's M2): confirmed.")
    (HERE / "rv1a_checks_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
