"""Compare the run 6 cold review (helper agent) of S_R3,0 with the lead's committed output. Run from anywhere.

The reviewer's values are copied from its report (2026-12-14, run 6), as decimal strings and closed forms:
  S_R3,0 to 30 digits with its error estimate (below 1e-26: its 40- and 120-digit runs differ by 3e-28 and 5e-27);
  closed forms of S_R3,0 that its PSLQ search identified at 120 digits (an identification, not a derivation; this
  script only checks that they match the reported decimals);
  <1/r12^3> exactly (SymPy), as closed forms in ln 2 and ln 3.
The lead's values are read from
  s_r3_lo_output.txt              S_R3,0 in float64 and its u (route 1, the value the assembly uses);
  s_r3_lo_mp_output.txt           S_R3,0 and Q9_0 = <1/r12^3> at 30 digits (route 1 in mpmath, 16 and 24 nodes);
  e70_lo_quadrature_output.txt    Q9 = <1/r12^3> in float64 (run 5).
Differences are taken in decimal arithmetic, so the 30-digit comparison is not limited by float64.

The lead's error estimate for its 30-digit values is twice the 16 -> 24 node change plus twice |norm/exact - 1| times
the value. The second part is there because the lead's radial panels stop at r = 64 (oo_t3_3p.EDGES): the missing
tail shows up as a norm deficit of a few 1e-22 (printed in s_r3_lo_mp_output.txt), and S_R3,0 and Q9_0 are ratios
to the computed norm. This only matters at the 1e-22 level; the float64 values that the assembly uses carry
u = 1e-13.
"""

import decimal
import pathlib
import re

import mpmath

decimal.getcontext().prec = 40
D = decimal.Decimal
mpmath.mp.dps = 50

HERE = pathlib.Path(__file__).resolve().parent
LEAD = HERE.parent

# S_R3,0 and its error estimate, decimal strings from the report
REVIEW = {
    "3S": ("0.00860601562534582369384042228", "1e-26"),
    "3P": ("0.01127913991382735617727837520", "1e-26"),
}


def review_closed_forms():
    """The report's closed forms, at 50 digits: S_R3,0 (PSLQ identification) and <1/r12^3> (exact)."""
    l2, l3, pi2 = mpmath.log(2), mpmath.log(3), mpmath.pi ** 2
    q = mpmath.mpf
    s_r3 = {
        "3S": 7 * pi2 / 6 - q(47617) / 4050 + 6539 * l2 / 2430 + 101 * l3 / 1620 - 281 * l2 ** 2 / 81
        - 8 * l2 * l3 / 81 + 4 * l3 ** 2 / 81,
        "3P": 304 * pi2 / 2187 - q(12151) / 14580 - 10879 * l2 / 21870 + 233 * l3 / 4374 - 119 * l2 ** 2 / 243
        - 20 * l2 * l3 / 729 + 19 * l3 ** 2 / 1458 - mpmath.polylog(2, q(1) / 3) / 729,
    }
    r12m3 = {
        "3S": 376 * l2 / 27 + 4 * l3 / 81 - q(3926) / 405,
        "3P": 160 * l2 / 81 + 4 * l3 / 243 - q(1654) / 1215,
    }
    dec = lambda x: D(mpmath.nstr(x, 45, strip_zeros=False))  # noqa: E731
    return {st: dec(v) for st, v in s_r3.items()}, {st: dec(v) for st, v in r12m3.items()}


def lead_values():
    f64 = {}
    for line in (LEAD / "s_r3_lo_output.txt").read_text().splitlines():
        if line.startswith("  RESULT "):
            p = line.split()
            f64[p[1]] = (D(p[3]), D(p[4]))
    text = (LEAD / "e70_lo_quadrature_output.txt").read_text()
    q9 = {}
    for st in ("S", "P"):
        m = re.search(rf"2\^3{st} Q9\s+=\s+(-?[\d.]+e[+-]\d+)\s+u\s+(\S+)", text)
        q9["3" + st] = (D(m.group(1)), D(m.group(2)))
    mp = {}
    pat = re.compile(r"^\s+(3[SP]), (\d+) nodes/panel: S_R3,0 = (\S+)\s+Q9_0 = (\S+)\s+norm/exact - 1 = (\S+)")
    for line in (LEAD / "s_r3_lo_mp_output.txt").read_text().splitlines():
        m = pat.match(line)
        if m:
            mp.setdefault(m.group(1), {})[int(m.group(2))] = (D(m.group(3)), D(m.group(4)), abs(D(m.group(5))))
    return f64, q9, mp


def main():
    f64, q9, mp = lead_values()
    cf_s, cf_q = review_closed_forms()
    print("Run 6 cold review of S_R3,0 = <psi0| r12^-3 R0 h_R0 |psi0>/<psi0|psi0> (leading order): lead against review")
    print("(differences are lead - review; 'agree' means |difference| <= the sum of the two error estimates,")
    print(" where the lead's 30-digit error estimate is twice its 16 -> 24 node change plus twice its norm deficit")
    print(" times the value; see the docstring; the review's <1/r12^3> is exact, error estimate 0)")
    for st in ("3S", "3P"):
        s_rev, u_rev = (D(x) for x in REVIEW[st])
        q_rev, uq_rev = cf_q[st], D(0)
        print(f"  {st}: review S_R3,0 = {s_rev} (u {float(u_rev):.0e}); its PSLQ closed form minus this decimal:"
              f" {float(cf_s[st] - s_rev):+.1e}")
        print(f"      review <1/r12^3> (exact closed form) = {q_rev}")
        s_l, u_l = f64[st]
        d = s_l - s_rev
        print(f"      S_R3,0 lead float64 {s_l} (u {float(u_l):.0e}): difference {float(d):+.2e},"
              f" agree: {abs(d) <= u_l + u_rev}")
        n_lo, n_hi = sorted(mp[st])[:2]
        s_hi, q_hi, dn = mp[st][n_hi]
        s_lo, q_lo, _ = mp[st][n_lo]
        u_mp = 2 * abs(s_hi - s_lo) + 2 * dn * abs(s_hi)
        d = s_hi - s_rev
        print(f"      S_R3,0 lead 30 digits ({n_hi} nodes) {s_hi}: difference {float(d):+.2e},"
              f" lead's u {float(u_mp):.1e}, agree: {abs(d) <= u_mp + u_rev}")
        q_l, uq_l = q9[st]
        d = q_l - q_rev
        print(f"      <1/r12^3> lead float64 (run 5, Q9) {q_l} (u {float(uq_l):.0e}): difference {float(d):+.2e},"
              f" agree: {abs(d) <= uq_l + uq_rev}")
        uq_mp = 2 * abs(q_hi - q_lo) + 2 * dn * abs(q_hi)
        d = q_hi - q_rev
        print(f"      <1/r12^3> lead 30 digits ({n_hi} nodes) {q_hi}: difference {float(d):+.2e},"
              f" lead's u {float(uq_mp):.1e}, agree: {abs(d) <= uq_mp + uq_rev}")


if __name__ == "__main__":
    main()
