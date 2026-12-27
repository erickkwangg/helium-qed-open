"""W3c run 122: the 2³P version of section 43's direct check of appendix A's printed D1 ("the printed D1 itself,
checked through He+"), for section 128's open item 4, the formula's own error in u_D of rule HE2P-E1's draft, in code,
with its one-electron calibration (NOTES.md section 138). A DRAFT; it names no basis of the rule.

ONE ELECTRON ONLY FOR EVERY NUMBER THIS FILE PRINTS. Run 122 saw the lead's numbers at its start (NOTES.md section 0),
so it forms no helium number: `check` and `from_records` are written for a later blind run and are run here only on
synthetic records (he_el1p_sum.fake_records) whose answer is exact. No helium record is read by any command below.

Why. Rule HE2P-E1's D1 = D1,pr(Phi) + kappa rho(Phi) (he_el1p_const.constants). Section 122's kappa comes from
differences of rows between Phi, so a Phi-independent error of the printed formula cancels in it. For 2³S, section 43
bounded that error by fitting W(k) itself on one psi's rows and subtracting the fit's bias, measured with the same forms
and windows on He+'s exact rows (D1 known): -0.053 to +0.039 on the six windows up to 1e5. The same check for 2³P needs
(a) the sum's full rows F(k) = k P_L1,N(k) at large k (both parts, all three channels, the 2³S pole kept: the printed
D1 holds for the full resolvent), (b) Phi's own A1, B1(Phi), C1(Phi) and its D1,pr, and (c) a one-electron calibration
whose large-k shape is 2³P's: an inner 1s electron at Z = 2 and an outer 2p electron, screened (Z_out = 1) or not
(Z_out = 2). On a product state the rows are the sum of the two electrons' rows (hyd_2p_pl1_tail.py, section 90) and
the fit is linear in W, so the model's bias is 1s's bias plus 2p's.

    W(k) = k [F(k) - A1 - B1/sqrt(k) - C1 ln k / k]  ->  D1 + (E + F ln k)/sqrt(k) + G/k + ...,

fitted with he_d1_gap's FORMS on its WINDOWS (equal weights, he_d1_gap.lsq, at 30 digits), as section 43 did.
    bias(form, window) = D_fit - D1 on the model's exact rows with its exact constants;
    check: D_fit - D_ref and D_fit - D_ref - bias, for a sum's rows with Phi's constants and a reference D_ref
           (D1,pr(Phi) for the formula alone, or D1,pr + kappa rho for the whole constant).
Scaled subtraction (an option, section 138): a helium state's inner electron has another density at the
nucleus than He+, lambda = B1(state)/B1(He+), and the k^-3/2 terms that make the bias scale with it to first
order; `check(..., scale=lambda)` subtracts lambda x 1s's bias. Section 43 subtracted it unscaled.

Nodes. Section 43's 15 k (he_d1_gap.KS, 100 to 1e6). The row drivers' X panel (he_el1p_rows.nodes(("X",)), the
16 nodes of he_2p_ver_lnk.KS) holds 13 of them, 100 to 1e5; 3e5 and 1e6 are made by no 2³P driver yet, so the two
windows that reach 1e6 need two more nodes. The windows inside 1e5 are section 43's six.

Rows here: 2p at Z_out = 1 and 2 on hyd_2p_pl1_tail's L240 (main) and L200 (check), and 1s at Z = 2 on L240 as a check
of section 43's He+ rows (hyd_el1's L96, he_el1_rows/d1_gap_hep.json, which the calibration uses, as section 43 did);
FLINT ball solves at 400 bits; record he_el1p_formula_rows.json. Exact constants: 1s hyd_el1.constants(2) (projected
D1, section 9), 2p hyd_2p_pl1_tail.exact_constants (A1 = -7 Z^4/48, B1 = C1 = 0, D1 = Z^6/64).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1p_formula.py rows [WORKERS]   (the one-electron rows, stored)
      python helium/checks/w3c/he_el1p_formula.py calib     (the bias tables, the checks against section 43's printed
          He+ bias and between ladders, and the check on fake records; output he_el1p_formula_output.txt)
Every number this file prints is an estimate in the sense of PREREGISTRATION.md section 2 (finite one-electron bases,
least-squares fits), except the exact constants.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_d1_gap as dg  # noqa: E402

KS = tuple(dg.KS)                                           # section 43's 15 k, 100 to 1e6
FORMS = dg.FORMS
WINDOWS = tuple(dg.WINDOWS)
ROWS = os.path.join(HERE, "he_el1p_formula_rows.json")
OUTPUT = os.path.join(HERE, "he_el1p_formula_output.txt")
HEP_ROWS = dg.HEP                                           # section 43's He+ rows (hyd_el1 L96, 60 digits)
SECTION43_OUTPUT = os.path.join(HERE, "he_d1_gap_output.txt")
Z_IN = 2
Z_OUTS = (1, 2)
LADDERS = ("L240", "L200")
FIT_DPS = 30


def x_nodes():
    """The row drivers' X panel nodes with k >= 100 (k strings), as he_el1p_rows.nodes(("X",)) gives them."""
    import he_2p_ver_lnk as vl
    return tuple(k for k in vl.KS if mp.mpf(k) >= 100)


def windows_on(ks):
    """WINDOWS whose every KS node lies in ks."""
    have = set(ks)
    out = []
    for lo, hi in WINDOWS:
        need = [k for k in KS if mp.mpf(lo) <= mp.mpf(k) <= mp.mpf(hi)]
        if all(k in have for k in need):
            out.append((lo, hi))
    return tuple(out)


# --- one-electron rows and constants -----------------------------------------------------------------------------------

_JOB = None


def _kp_job(ks):
    v = _JOB.kp(ks)
    return ks, v.mid().str(60, radius=False), float(v.rad())


def rows_build(workers=4, path=ROWS):
    """k P_L1 of 2p (Z_out = 1, 2) and 1s (Z = 2) at KS on L240 and L200 (2p) and L240 (1s), FLINT balls at 400 bits;
    stored as {key: {k: [midpoint, radius]}}, key '<state> Z<Z> <ladder>'."""
    import multiprocessing as mpc
    import hyd_2p_pl1_tail as t
    global _JOB
    jobs = [("2p", z, lab) for z in Z_OUTS for lab in LADDERS] + [("1s", Z_IN, "L240")]
    st = json.load(open(path)) if os.path.exists(path) else {
        "what": "k P_L1(k) of hydrogen-like 2p and 1s at he_d1_gap.KS (section 43's 15 k), hyd_2p_pl1_tail.Rows "
                "(radial reduction, FLINT arb at 400 bits): [midpoint, ball radius] (W3c run 122, he_el1p_formula.py)",
        "rows": {}, "seconds": {}}
    for name, z, lab in jobs:
        key = f"{name} Z{z} {lab}"
        if key in st["rows"]:
            continue
        t0 = time.time()
        _JOB = t.Rows(name, z, t.LADDERS[lab])
        tb = time.time() - t0
        with mpc.get_context("fork").Pool(workers) as pool:
            vals = pool.map(_kp_job, KS, chunksize=1)
        st["rows"][key] = {k: [a, rad] for k, a, rad in vals}
        st["seconds"][key] = {"build": round(tb, 1), "rows": round(time.time() - t0 - tb, 1)}
        print(f"{key}: build {tb:.0f} s, rows {time.time() - t0 - tb:.0f} s; max radius "
              f"{max(rad for _, _, rad in vals):.1e}", flush=True)
        with open(path, "w") as fh:
            json.dump(st, fh, indent=0)
    return st


def one_rows(name, z, lab, path=ROWS):
    """{k: k P_L1} (mpf) of one stored one-electron set; ('1s', 2, 'L96') reads section 43's He+ rows."""
    if (name, z, lab) == ("1s", Z_IN, "L96"):
        hr = json.load(open(HEP_ROWS))["rows"]
        return {k: mp.mpf(hr[k][0]) for k in KS}
    d = json.load(open(path))["rows"][f"{name} Z{z} {lab}"]
    return {k: mp.mpf(d[k][0]) for k in KS}


def one_constants(name, z):
    """Exact A1, B1, C1, D1 (mpf): 1s by hyd_el1.constants (section 43's), 2p by hyd_2p_pl1_tail.exact_constants."""
    if name == "1s":
        import hyd_el1
        ex = hyd_el1.constants(z)
        return {n: mp.mpf(ex[n]) for n in ("A1", "B1", "C1", "D1")}
    import hyd_2p_pl1_tail as t
    return t.consts_mp(name, z)


def model(z_out, lab="L240", one_s="L96", path=ROWS):
    """The product model 1s(Z = 2) 2p(Z_out): rows {k: k P_L1} and exact constants, each the sum of the two electrons'.
    z_out None gives 1s alone."""
    F = one_rows("1s", Z_IN, one_s, path)
    c = one_constants("1s", Z_IN)
    if z_out is not None:
        F2 = one_rows("2p", z_out, lab, path)
        c2 = one_constants("2p", z_out)
        F = {k: F[k] + F2[k] for k in KS}
        c = {n: c[n] + c2[n] for n in c}
    return F, c


# --- W and the fits ----------------------------------------------------------------------------------------------------

def w_of(F, c, ks=None):
    """W(k) = k [F(k) - A1 - B1/sqrt k - C1 ln k / k] at the nodes ks (default: F's)."""
    with mp.workdps(FIT_DPS + 10):
        out = {}
        for kk in (F if ks is None else ks):
            k = mp.mpf(kk)
            out[kk] = k * (F[kk] - c["A1"] - c["B1"] / mp.sqrt(k) - c["C1"] * mp.log(k) / k)
        return out


def fits(W, d_ref):
    """{(form, (lo, hi)): (D_fit - d_ref, rms)} for every form and every window whose KS nodes are all in W, with at
    least two more nodes than the form has terms (section 43's rule)."""
    out = {}
    with mp.workdps(FIT_DPS):
        for name, cols in FORMS.items():
            for lo, hi in windows_on(W.keys()):
                ks = [k for k in KS if mp.mpf(lo) <= mp.mpf(k) <= mp.mpf(hi)]
                if len(ks) < len(cols) + 2:
                    continue
                coef, rms = dg.lsq([mp.mpf(k) for k in ks], [W[k] for k in ks], cols)
                out[(name, (lo, hi))] = (coef[0] - d_ref, rms)
    return out


def bias(z_out, lab="L240", one_s="L96", path=ROWS):
    """The model's fit bias {(form, window): (D_fit - D1, rms)}; z_out None: 1s alone (section 43's He+ bias)."""
    F, c = model(z_out, lab, one_s, path)
    return fits(w_of(F, c), c["D1"])


def part_bias(z_out, lab="L240", path=ROWS):
    """{(form, window): bias} of the 1s part (z_out None: section 43's He+ rows) or of the 2p electron alone."""
    if z_out is None:
        return {key: v[0] for key, v in bias(None).items()}
    c2 = one_constants("2p", z_out)
    return {key: v[0] for key, v in fits(w_of(one_rows("2p", z_out, lab, path), c2), c2["D1"]).items()}


def check(F, consts, d_ref, z_out=1, lab="L240", path=ROWS, scale=1):
    """For a sum's full rows F {k string: k P_L1,N} with Phi's constants {A1, B1, C1}: per form and window inside F's
    nodes, (D_fit - d_ref, D_fit - d_ref - [scale x 1s's bias + 2p(z_out)'s bias], rms). scale = 1 is section 43's
    subtraction; scale = lambda = B1(Phi)/B1(He+) (the inner electron's density at the nucleus against He+'s) is the
    scaled one of section 138 (an option to test on section 43's 2³S rows first). z_out None: 1s alone. NOT RUN ON
    HELIUM IN RUN 122."""
    got = fits(w_of(F, consts), d_ref)
    b1 = part_bias(None)
    b2 = part_bias(z_out, lab, path) if z_out is not None else {key: 0 for key in b1}
    return {key: (v[0], v[0] - scale * b1[key] - b2[key], v[1]) for key, v in got.items()}


def from_records(pwf, pver, form="B", nodes=None):
    """F {k: k P_L1,N full} at the nodes (default the X panel's from 100) from one P_pwf record and P_ver's three, by
    he_el1p_sum.assemble (the full rows, 2³S pole kept), and Phi's A1 from the P_pwf record."""
    import he_el1p_sum as su
    nodes = x_nodes() if nodes is None else tuple(nodes)
    rows, _ = su.assemble(pwf, pver, form, nodes)
    return {k: rows[k][0] for k in nodes}, su.a1(pwf, form)


# --- the calibration and its checks ------------------------------------------------------------------------------------

def section43_bias(path=SECTION43_OUTPUT):
    """Section 43's printed He+ bias strings {(form, (lo, hi)): string} from he_d1_gap_output.txt."""
    import re
    pat = re.compile(r"^\s*(.+?)\s+k\s+(\d+) to\s+(\d+): He\+ bias\s+(\S+)")
    out = {}
    for line in open(path, encoding="utf-8"):
        m = pat.match(line)
        if m:
            out[(m.group(1), (m.group(2), m.group(3)))] = m.group(4)
    return out


def _agrees(value, printed):
    """value printed as mp.nstr(value, 4) equals the printed string (section 43's format)."""
    with mp.workdps(FIT_DPS):
        return mp.nstr(value, 4) == printed


def fake_check():
    """from_records and check's fit on he_el1p_sum's synthetic records at the X panel's nodes: pure 2³S poles and
    pole-free parts whose A1 and D1 are exact (B1 = C1 = 0). {form: {(name, window): D_fit - D1_exact}}."""
    import he_el1p_sum as su
    nodes = x_nodes()
    pwf, pver, exact = su.fake_records(extra=nodes)
    out = {}
    for form in su.FORMS:
        F, a1 = from_records(pwf, pver, form, nodes)
        c = exact[form][1]
        # the record's A1 is P_pwf's (in real records P_ver has no part of A1, section 39; the fake P_ver's poles do)
        a1_pwf = -(mp.mpf(su.FAKE["residue"][form]) + mp.mpf(su.FAKE["residue"]["Q"]))
        if abs(a1 - a1_pwf) > mp.mpf(10) ** -25:
            raise AssertionError(f"fake P_pwf A1 {a1} against {a1_pwf}")
        out[form] = {key: v[0] for key, v in fits(w_of(F, c), c["D1"]).items()}
    return out


def scaled_model_check(s_in, z_out=1):
    """The model with its 1s part scaled by s_in (rows and constants) through check, a test of the scale option:
    the largest |residual| with scale = s_in, and the largest |residual + (1 - s_in) x 1s's bias| with scale = 1
    (both 0 by linearity)."""
    F1 = one_rows("1s", Z_IN, "L96")
    c1 = one_constants("1s", Z_IN)
    F2 = one_rows("2p", z_out, "L240")
    c2 = one_constants("2p", z_out)
    F = {k: s_in * F1[k] + F2[k] for k in KS}
    c = {n: s_in * c1[n] + c2[n] for n in c1}
    b1 = part_bias(None)
    a = check(F, c, c["D1"], z_out, scale=s_in)
    b = check(F, c, c["D1"], z_out, scale=1)
    return {"scaled": max(abs(v[1]) for v in a.values()),
            "unscaled": max(abs(b[key][1] + (1 - s_in) * b1[key]) for key in b)}


def calib(path=ROWS, show=True):
    lines = []

    def p(s=""):
        lines.append(s)
        if show:
            print(s, flush=True)

    mp.mp.dps = 60
    p("he_el1p_formula calib (W3c run 122; one electron and synthetic records only; estimates)")
    p(f"nodes: section 43's {len(KS)} k {KS[0]} to {KS[-1]}; the X panel from 100: {len(x_nodes())} k to "
      f"{x_nodes()[-1]}; windows inside the X panel: {', '.join(f'({a}, {b})' for a, b in windows_on(x_nodes()))}")
    for name, z in (("1s", Z_IN),) + tuple(("2p", z) for z in Z_OUTS):
        c = one_constants(name, z)
        p(f"exact constants {name} Z = {z}: " + ", ".join(f"{n} {mp.nstr(c[n], 15)}" for n in ("A1", "B1", "C1", "D1")))
    # check 1: 1s on L96 (section 43's rows) against section 43's printed He+ bias
    b1s = bias(None)
    pr = section43_bias()
    same = [key for key in pr if key in b1s and _agrees(b1s[key][0], pr[key])]
    p(f"\ncheck 1: 1s (Z = 2) bias on section 43's He+ rows against its printed He+ bias: {len(same)} of {len(pr)} "
      f"printed entries equal at every printed digit" + ("" if len(same) == len(pr) else
                                                        f"; differ: {sorted(set(pr) - set(same))}"))
    # check 2: rows between ladders
    F96 = one_rows("1s", Z_IN, "L96", path)
    F240 = one_rows("1s", Z_IN, "L240", path)
    c1 = one_constants("1s", Z_IN)
    W96, W240 = w_of(F96, c1), w_of(F240, c1)
    p("check 2: 1s (Z = 2), W on L240 minus W on section 43's L96 rows: "
      + ", ".join(f"{k} {mp.nstr(W240[k] - W96[k], 2)}" for k in KS))
    for z in Z_OUTS:
        c2 = one_constants("2p", z)
        Wa = w_of(one_rows("2p", z, "L240", path), c2)
        Wb = w_of(one_rows("2p", z, "L200", path), c2)
        p(f"check 2: 2p (Z = {z}), W on L240 minus W on L200: max |dW| "
          f"{mp.nstr(max(abs(Wa[k] - Wb[k]) for k in KS), 2)} (at k {max(KS, key=lambda k: abs(Wa[k] - Wb[k]))})")
    # the 2p electron's W - D1 and its bias
    for z in Z_OUTS:
        c2 = one_constants("2p", z)
        W2 = w_of(one_rows("2p", z, "L240", path), c2)
        p(f"\n2p (Z = {z}), W - D1 (= y/sqrt k): " + ", ".join(f"{k} {mp.nstr(W2[k] - c2['D1'], 3)}" for k in KS))
    b2 = {z: fits(w_of(one_rows("2p", z, "L240", path), one_constants("2p", z)), one_constants("2p", z)["D1"])
          for z in Z_OUTS}
    b2c = {z: fits(w_of(one_rows("2p", z, "L200", path), one_constants("2p", z)), one_constants("2p", z)["D1"])
           for z in Z_OUTS}
    p("\nbiases D_fit - D1 by form and window (equal weights): 1s (Z = 2, section 43's He+ rows), the 2p electron at "
      "Z_out = 1 and 2 (L240; in brackets L240 minus L200), and 2p's bias over 1s's (share/1s; the model's bias is "
      "the sum, check 3)")
    for name in FORMS:
        p(f"  {name}")
        for lo, hi in WINDOWS:
            key = (name, (lo, hi))
            if key not in b1s:
                continue
            s =(f"    k {lo:>5s} to {hi:>7s}: 1s {mp.nstr(b1s[key][0], 6):>12s}   2p(1) {mp.nstr(b2[1][key][0], 3):>10s} "
                 f"({mp.nstr(b2[1][key][0] - b2c[1][key][0], 2):>8s})   2p(2) {mp.nstr(b2[2][key][0], 3):>10s} "
                 f"({mp.nstr(b2[2][key][0] - b2c[2][key][0], 2):>8s})   share/1s: Z_out 1 "
                 f"{mp.nstr(b2[1][key][0] / b1s[key][0], 2):>8s}, Z_out 2 {mp.nstr(b2[2][key][0] / b1s[key][0], 2):>8s}")
            p(s)
    # linearity: the model's bias is the sum
    bm = bias(1)
    lin = max(abs(bm[key][0] - b1s[key][0] - b2[1][key][0]) for key in bm)
    p(f"\ncheck 3: the model 1s 2p(1)'s bias minus (1s's + 2p(1)'s), largest over forms and windows: {mp.nstr(lin, 2)}")
    # summary of the shares
    for z in Z_OUTS:
        g = [key for key in b2[z] if "G/k" in key[0]]
        p(f"2p at Z_out = {z}: largest |bias| {mp.nstr(max(abs(v[0]) for v in b2[z].values()), 3)} over all forms and "
          f"windows; {mp.nstr(max(abs(b2[z][key][0]) for key in g), 3)} over the forms with G/k; on the X panel's "
          f"windows {mp.nstr(max(abs(v[0]) for key, v in b2[z].items() if key[1] in windows_on(x_nodes())), 3)}")
    # check 4: the fake records through from_records
    fk = fake_check()
    for form, d in fk.items():
        g = {key: v for key, v in d.items() if "G/k" in key[0]}
        p(f"check 4: fake records (he_el1p_sum.fake_records at the X panel's nodes), form ({form}): D_fit - D1_exact "
          f"largest {mp.nstr(max(abs(v) for v in d.values()), 2)} over {len(d)} fits, "
          f"{mp.nstr(max(abs(v) for v in g.values()), 2)} over the {len(g)} with G/k")
    # the scaled subtraction: 1 % of lambda, and its test on a scaled model
    off = "D + a k + (E + F ln k)/sqrt(k) + G/k"
    eff = {w: b1s[(off, w)][0] / 100 for w in WINDOWS}
    p("\nscaled subtraction: 1 % of lambda moves the residual by 0.01 x 1s's bias; on the offset form " + off + ": "
      + ", ".join(f"({a}, {b}) {mp.nstr(v, 3)}" for (a, b), v in eff.items()))
    sc = scaled_model_check(mp.mpf("0.99"))
    p(f"check 5: the model with its 1s part scaled by 0.99 (rows and constants): check(scale = 0.99) residual at most "
      f"{mp.nstr(sc['scaled'], 2)}; check(scale = 1) minus (-0.01 x 1s's bias) at most {mp.nstr(sc['unscaled'], 2)}")
    with open(OUTPUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return lines


def main(argv):
    if not argv or argv[0] not in ("rows", "calib"):
        print(__doc__)
        return 2
    if argv[0] == "rows":
        rows_build(int(argv[1]) if len(argv) > 1 else 4)
    else:
        calib()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
