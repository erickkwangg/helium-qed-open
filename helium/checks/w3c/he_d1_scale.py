"""W3c run 123: section 138's scaled subtraction tested on section 43's own 2³S rows (NOTES.md section 139). Blind to
the lead (NOTES.md section 0). No integral over k, no value of E_L1, no comparison with the lead or a published value.

Why. Section 43 checked appendix A's printed D1 for 2³S directly: it fitted W(k) = k[k P_L1,N - A1 - B1/sqrt k -
C1 ln k/k] on one psi's rows with he_d1_gap's FORMS on its WINDOWS and subtracted the same fit's bias measured on He+'s
exact rows, unscaled ("the printed D1 itself, checked through He+": -0.053 to +0.039 on the offset form's six windows
up to 1e5). Section 138 (run 122) proposed an option, he_el1p_formula.check(..., scale=lambda), which subtracts
lambda x He+'s bias, lambda = B1(psi)/B1(He+), the state's density at the nucleus against He+'s: if the bias came from
k^-3/2 terms proportional to that density, it would scale with lambda to first order. Its proposal 3: test it on
section 43's 2³S rows before using it for 2³P. Here:

    r_w(s) = D_fit,w - D1,pr(psi) - s b_w,   b_w = He+'s bias on window w (same form),

for s = 1 (section 43) and s = lambda, on S(5), S(6), S(7). A window-independent part of r (the gap g(psi) and any
psi-independent error of the formula) is the same on every window; the bias part is not. So the test asks which s
leaves r flatter across the windows, and a least-squares line r_w(1) = c + mu b_w over a form's windows reads the
data's own scale, mu = lambda_eff - 1 (lambda_eff = 1: section 43's subtraction; lambda_eff = lambda: section 138's).
The windows share rows, so mu's scatter between forms and windows, not a formal error, is its uncertainty.

The rows, A1, B1(psi), C1(psi) and D1,pr(psi) are section 43's, formed by the same lines as he_d1_gap.fit (rows
he_el1_rows/d1_gap_half7.json, rule HE-E2's `half` at omega 7, N 848; D1,pr in reading (a), run 30's first-order part
plus the second-order term on the rows' delta psi_A); He+'s rows are section 43's (hyd_el1 L96). The fits are
he_el1p_formula.check's (he_d1_gap.lsq at 30 digits), which must give section 43's printed values back (checked).

Run:  python helium/checks/w3c/he_d1_scale.py        (output he_d1_scale_output.txt, with `compare`'s lines at its end;
          about 10 s; needs hyd_2s_pl1's stored rows for `compare`)
Every number this file prints is an estimate in the sense of PREREGISTRATION.md section 2 (finite bases, least-squares
fits), except the exact He+ constants.
"""
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_d1_gap as dg  # noqa: E402
import he_el1p_formula as fm  # noqa: E402

OUTPUT = os.path.join(HERE, "he_d1_scale_output.txt")
MAIN = "D + a k + (E + F ln k)/sqrt(k) + G/k"          # section 43's main form, six windows up to 1e5
SHORT = "D + (E + F ln k)/sqrt(k) + G/k"               # section 43's second form, three windows up to 1e4
W5 = tuple(w for w in dg.WINDOWS if mp.mpf(w[1]) <= 100000)
W4 = (("100", "3000"), ("100", "10000"), ("300", "10000"))


def psi_data(path=dg.ROWS):
    """{omega_psi: {"F": {k: k P_L1,N}, "c": {A1, B1, C1}, "dpr": D1,pr, "d0": d0}} for S(5), S(6), S(7), by the lines of
    he_d1_gap.fit (the same rows, moments, printed first-order parts and second-order terms)."""
    import he_d2
    import he_pl1_bown
    st = json.load(open(path))
    sec = json.load(open(dg.SECOND)) if os.path.exists(dg.SECOND) else {}
    first, d0s, t1s = dg.printed_d1()
    Z = he_d2.Z
    out = {}
    for om in dg.PSIS:
        r = st[str(om)]
        m00, m01, m11, _ = he_pl1_bown.moments(om)
        mp.mp.dps = 30
        c = -m01 / m00
        rho = m11 / (Z ** 2 * m00) - 1
        dev = (m11 + 2 * Z * m01 + Z ** 2 * m00) / (Z ** 2 * m00)
        d0 = d0s[om]
        A1 = mp.mpf(r["a1a"]) + mp.mpf(r["a1q"])
        B1 = Z ** 2 / mp.sqrt(2) * d0 * (1 - dev)
        C1 = mp.mpf(Z) ** 3 / 2 * d0 * (1 + 3 * (c / Z - 1) - 2 * rho)
        T1 = mp.mpf(sec[str(om)]["T1"]) if str(om) in sec else t1s.get(om)
        F = {}
        for kk in dg.KS:
            row = r["rows"][kk]
            F[kk] = mp.mpf(row["kTA"]) + mp.mpf(row["kTQ"]) + mp.mpf(row["kPver_N"])
        out[om] = {"F": F, "c": {"A1": A1, "B1": B1, "C1": C1}, "dpr": first[om] + T1, "d0": d0}
    return out


def hep_constants():
    import hyd_el1
    mp.mp.dps = 30
    ex = hyd_el1.constants(2)
    return {n: mp.mpf(ex[n]) for n in ("A1", "B1", "C1", "D1")}


def lambdas(data):
    """{omega_psi: (lambda_B, lambda_C, lambda_d)}: B1(psi)/B1(He+) (section 138's), C1(psi)/C1(He+), and the density
    ratio 2 d0(psi)/(4 Z^3) (d0 = <4 pi d3(r1)>; He+'s 4 pi |psi(0)|^2 = 4 Z^3 = 32)."""
    h = hep_constants()
    return {om: (v["c"]["B1"] / h["B1"], v["c"]["C1"] / h["C1"], 2 * v["d0"] / 32) for om, v in data.items()}


def residuals(data, om, scale=1):
    """he_el1p_formula.check on S(om)'s rows: {(form, window): (D_fit - D1,pr, r(scale), rms)}, 1s (He+) bias only."""
    v = data[om]
    return fm.check(v["F"], v["c"], v["dpr"], z_out=None, scale=scale)


def printed(path=os.path.join(HERE, "he_d1_gap_output.txt")):
    """Section 43's printed direct-fit strings {(form, window): {om: (D_fit - D1,pr, bracket)}}."""
    head = re.compile(r"^\s*(.+?)\s+k\s+(\d+) to\s+(\d+): He\+ bias\s+\S+ \(rms \S+\)(.*)$")
    item = re.compile(r"S\((\d)\)\s+(\S+)\s+\((\S+)\)")
    out = {}
    for line in open(path, encoding="utf-8"):
        m = head.match(line)
        if m:
            out[(m.group(1), (m.group(2), m.group(3)))] = {int(a): (b, c) for a, b, c in item.findall(m.group(4))}
    return out


def agree_printed(data, res1):
    """(entries, mismatches): every printed value and bracket of section 43 against s = 1's at the printed digits."""
    pr = printed()
    n, bad = 0, []
    with mp.workdps(30):
        for key, per in pr.items():
            for om, (val, br) in per.items():
                got = res1[om][key]
                n += 1
                if mp.nstr(got[0], 4) != val or mp.nstr(got[1], 3) != br:
                    bad.append((key, om, val, br, mp.nstr(got[0], 4), mp.nstr(got[1], 3)))
    return n, bad


def line_fit(bs, rs):
    """Least squares r = c + mu b with equal weights: (c, mu, rms)."""
    coef, rms = dg.lsq(bs, rs, [lambda b: 1, lambda b: b])
    return coef[0], coef[1], rms


def scale_table(data, lam, form, windows):
    """Per psi on the form's windows: b_w, r_w(1), r_w(lambda), the spreads, and the line fit (c, mu, rms)."""
    b1 = fm.part_bias(None)
    out = {}
    for om in data:
        r1 = residuals(data, om, 1)
        rl = residuals(data, om, lam[om][0])
        bs = [b1[(form, w)] for w in windows]
        u = [r1[(form, w)][1] for w in windows]
        s = [rl[(form, w)][1] for w in windows]
        c, mu, rms = line_fit(bs, u)
        out[om] = {"b": bs, "r1": u, "rl": s, "spread1": max(u) - min(u), "spreadl": max(s) - min(s),
                   "c": c, "mu": mu, "rms": rms}
    return out


def main():
    t0 = time.time()
    data = psi_data()
    tm = time.time() - t0
    mp.mp.dps = 30
    lam = lambdas(data)
    res1 = {om: residuals(data, om, 1) for om in data}
    n, bad = agree_printed(data, res1)
    lines = []

    def p(s=""):
        print(s, flush=True)
        lines.append(s)

    p("he_d1_scale (W3c run 123): section 138's scaled subtraction on section 43's 2³S rows (rule HE-E2's half at "
      "omega 7, N 848; S(5), S(6), S(7)); r_w(s) = D_fit,w - D1,pr(psi) - s x He+'s bias b_w on window w, same form")
    p(f"  psi data by he_d1_gap.fit's lines in {tm:.0f} s; check: section 43's printed D_fit - D1,pr and bracket "
      f"(s = 1) for S(5), S(6), S(7): {n - len(bad)} of {n} entries equal at the printed digits")
    for b in bad:
        p(f"    MISMATCH {b}")
    h = hep_constants()
    p(f"  He+ (Z = 2): B1 = {mp.nstr(h['B1'], 12)}, C1 = {mp.nstr(h['C1'], 12)}")
    for om in data:
        lb, lc, ld = lam[om]
        p(f"  S({om}): B1(psi) = {mp.nstr(data[om]['c']['B1'], 12)}, C1(psi) = {mp.nstr(data[om]['c']['C1'], 12)}, "
          f"d0 = {mp.nstr(data[om]['d0'], 12)};  lambda = B1(psi)/B1(He+) = {mp.nstr(lb, 8)} (C1 ratio "
          f"{mp.nstr(lc, 8)}, density ratio 2 d0/32 = {mp.nstr(ld, 8)})")
    for form, windows, what in ((MAIN, W5, "section 43's main form, six windows up to 1e5"),
                                (SHORT, W4, "section 43's second form, its three windows up to 1e4")):
        tab = scale_table(data, lam, form, windows)
        p()
        p(f"{form} ({what}); r(1): section 43's subtraction, r(lambda): section 138's; line fit r(1) = c + mu b")
        p("  window           b (He+ bias)   " + "".join(f"S({om}) r(1)    r(lambda)    ".rjust(28) for om in data))
        for i, w in enumerate(windows):
            p(f"  ({w[0]:>4s}, {w[1]:>6s})  {mp.nstr(tab[7]['b'][i], 6):>12s}   "
              + "".join(f"{mp.nstr(tab[om]['r1'][i], 4):>11s} {mp.nstr(tab[om]['rl'][i], 4):>11s}      "
                        for om in data))
        for om in data:
            t = tab[om]
            p(f"  S({om}): spread over the windows r(1) {mp.nstr(t['spread1'], 4)}, r(lambda) "
              f"{mp.nstr(t['spreadl'], 4)};  line fit: mu = lambda_eff - 1 = {mp.nstr(t['mu'], 4)} (lambda - 1 = "
              f"{mp.nstr(lam[om][0] - 1, 4)}), c = {mp.nstr(t['c'], 4)}, rms {mp.nstr(t['rms'], 3)}")
    p()
    p("mu on every form, on the windows up to 1e4 and up to 1e5 (r(1) = c + mu b; S(7)); forms without an offset term "
      "carry the basis's error on windows that reach 1e5 (section 43)")
    b1 = fm.part_bias(None)
    for form in dg.FORMS:
        for tag, windows in (("to 1e4", [w for w in dg.WINDOWS if mp.mpf(w[1]) <= 10000]), ("to 1e5", W5)):
            ws = [w for w in windows if (form, w) in res1[7]]
            if len(ws) < 3:
                continue
            c, mu, rms = line_fit([b1[(form, w)] for w in ws], [res1[7][(form, w)][1] for w in ws])
            p(f"  {form:42s} {tag} ({len(ws)} windows): mu = {mp.nstr(mu, 4):>10s}   c = {mp.nstr(c, 4):>10s}   "
              f"rms {mp.nstr(rms, 3)}")
    p(f"\n(total {time.time() - t0:.0f} s)")
    with open(OUTPUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return data, lam, res1


def compare(show=True, write=True):
    """Section 139's sum reading: if 2³S's bias is He+'s (unscaled) plus its 2s electron's own, and that electron's bias
    is hydrogenic 2s's (hyd_2s_pl1, Z = 2, density 1/8 of He+'s) times its density, then mu = (lambda - 1) x 8 mu',
    mu' the line slope of D_fit(W(2s)) on He+'s bias, form by form. {(form, tag): (mu S(5), S(6), S(7), mu', pred)}."""
    import hyd_2s_pl1 as hs
    data = psi_data()
    mp.mp.dps = 30
    lam = lambdas(data)
    res1 = {om: residuals(data, om, 1) for om in data}
    one = hs.fit(show=False, write=False)
    b1 = fm.part_bias(None)
    out = {}
    lines = ["", "compare (section 139): mu of 2³S's rows (line fit r(1) = c + mu b, S(5), S(6), S(7)) against the sum "
             "reading's (lambda - 1) x 8 mu', mu' from hydrogenic 2s at Z = 2 (hyd_2s_pl1.fit), lambda - 1 = "
             f"{mp.nstr(lam[7][0] - 1, 4)}"]
    for form in dg.FORMS:
        for tag, windows in (("to 1e4", [w for w in dg.WINDOWS if mp.mpf(w[1]) <= 10000]), ("to 1e5", W5)):
            ws = [w for w in windows if (form, w) in res1[7]]
            if len(ws) < 3 or (form, tag) not in one:
                continue
            mus = [line_fit([b1[(form, w)] for w in ws], [res1[om][(form, w)][1] for w in ws])[1] for om in data]
            mu2 = one[(form, tag)]["mu"]
            pred = (lam[7][0] - 1) * 8 * mu2
            out[(form, tag)] = tuple(mus) + (mu2, pred)
            lines.append(f"  {form:42s} {tag} ({len(ws)} windows): mu {', '.join(mp.nstr(m, 3) for m in mus):>26s}   "
                         f"2s mu' {mp.nstr(mu2, 4):>9s}   predicted mu {mp.nstr(pred, 3):>9s}")
    if show:
        print("\n".join(lines))
    if write:
        with open(OUTPUT, "a", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    return out


def sum_subtraction(show=True, write=True):
    """Section 139, after the first push: the sum reading's subtraction on 2³S, r_w = D_fit - D1,pr - b_w -
    8 (lambda - 1) x 2s's bias_w (hyd_2s_pl1.direct, 2s's own D1), on section 43's two G/k forms: is it flatter than
    r(1)? {(form, om): (spread of r(1), spread of the sum reading's r, list of r)}."""
    import hyd_2s_pl1 as hs
    data = psi_data()
    mp.mp.dps = 30
    lam = lambdas(data)
    b2 = hs.direct(show=False, write=False)["bias"]
    out = {}
    lines = ["", "sum_subtraction (section 139, after the first push): r(sum) = D_fit - D1,pr - b - 8 (lambda - 1) x 2s's "
             "bias, against r(1), on section 43's two G/k forms"]
    for form, windows in ((MAIN, W5), (SHORT, W4)):
        for om in data:
            r1 = residuals(data, om, 1)
            u = [r1[(form, w)][1] for w in windows]
            v = [u[i] - 8 * (lam[om][0] - 1) * b2[(form, w)] for i, w in enumerate(windows)]
            out[(form, om)] = (max(u) - min(u), max(v) - min(v), v)
            lines.append(f"  {form:38s} S({om}): r(sum) " + ", ".join(mp.nstr(x, 3) for x in v)
                         + f";  spread {mp.nstr(max(v) - min(v), 3)} against r(1)'s {mp.nstr(max(u) - min(u), 3)}")
    if show:
        print("\n".join(lines))
    if write:
        with open(OUTPUT, "a", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    return out


if __name__ == "__main__":
    main()
    compare()
    sum_subtraction()
