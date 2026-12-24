"""W3c (blind checker), run 38: the integrals I(-2, j, k) in closed form, so that the delta_j source of 2³P (he_2p_dj.py) is
fast on steep channel functions (NOTES.md section 51). No QED number.

Run 37 found d_entry 16 to 66 s per steep channel function, against 0.13 s on the state's own exponents (NOTES.md section 50).
An instrumented run (ω 3 state, kappa = 160) showed that every slow call is he_pl2.quad_I with i = -2, e = 0, k = -1 ... 7
and j >= -1: the kinetic part -<div1 Xi|lap1 Phi> pairs a 1/r1 of div1 Xi with a 1/r1 of lap1 Phi. These integrals have a
closed form.

    I(i, j, k) / pi^2 = Int d3r1 d3r2 r1^i r2^j r^k exp(-A r1 - B r2) / pi^2,   r = |r1 - r2|.

The angular average of r^k over the angle between r1 and r2 is [(r1 + r2)^n - |r1 - r2|^n] / (n r1 r2), n = k + 2, and
the angular measure is 8 pi^2, so (Sack's monopole, as he_pl2.py's k3_exact and r2_exact)

    I(i, j, k) / pi^2 = (8/n) Int Int r1^p r2^q [(r1 + r2)^n - |r1 - r2|^n] e^(-A r1 - B r2) dr1 dr2,   p = i + 1, q = j + 1.

For an integer n >= 1, in each ordering only the odd powers survive:
    r1 > r2:  (r1 + r2)^n - (r1 - r2)^n = 2 sum_{m odd <= n} C(n, m) r1^(n-m) r2^m,
    r1 < r2:  (r1 + r2)^n - (r2 - r1)^n = 2 sum_{m odd <= n} C(n, m) r1^m r2^(n-m),
so with p = -1 (i = -2), q >= 0 (j >= -1):

    I(-2, j, k) / pi^2 = (16/n) sum_{m odd <= n} C(n, m) [U(n - m - 1, q + m) + V(m - 1, q + n - m)],
    U(a, b) = Int_{r1 > r2} r1^a r2^b e^(...) = he_pl2._W(a, b, A, B),   V(a, b) = Int_{r1 < r2} ... = he_pl2._W(b, a, B, A).

Every term is positive (no cancellation). All are exact rationals except U(-1, s), s = q + n, met only for odd n (m = n):

    U(-1, s) = Int_0^inf r2^s e^(-B r2) E1(A r2) dr2 = s! Int_1^inf dt / (t (B + A t)^(s+1))
             = s!/B^(s+1) [ln((A + B)/A) - sum_{l=1}^{s} x^l / l],                      x = B/(A + B)   (log form)
             = s!/(A + B)^(s+1) sum_{l>=0} x^l / (s + 1 + l)                                              (series form).

The log form follows from 1/(t (B + A t)) = (1/B)(1/t - A/(B + A t)), which gives F_s = (F_{s-1} - 1/(s (A+B)^s))/B for
F_s = Int_1^inf dt/(t (B + A t)^(s+1)), F_0 = ln((A + B)/A)/B; the series form is the log form's tail, ln(1/(1 - x)) =
sum_l x^l/l. The series is used for x < 1/2 (steep r1: the log form would cancel about (s + 1) log10(1/x) digits), the log
form for x >= 1/2 (it then cancels at most about 0.3 (s + 1) digits; extra working digits cover that). `check` compares
both forms with each other and the closed form with he_pl2.quad_I (80-digit tanh-sinh), steep pairs included.
I(i, -2, k) is I(-2, i, k) with A and B exchanged.

Run:  python helium/checks/w3c/he_im2.py      (the comparisons; output he_im2_output.txt)
"""
import math
import os
import sys
import time
from fractions import Fraction
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_pl2 as hp  # noqa: E402

Q = flint.fmpq
EXTRA = 30        # working digits above the caller's for the one non-rational term


def _q(A):
    f = Fraction(A)
    return Q(f.numerator, f.denominator)


def u_m1(s, A, B, form=None):
    """U(-1, s) = Int_0^inf r2^s e^(-B r2) E1(A r2) dr2 at the current precision (A, B fmpq > 0, s >= 0).
    form: None (series for x < 1/2, log form otherwise), 'series' or 'log'."""
    x = B / (A + B)
    if form is None:
        form = "series" if x < Q(1, 2) else "log"
    dps = mp.mp.dps
    with mp.workdps(dps + EXTRA + s):
        xm = hp._mpf(x)
        if form == "series":
            tot, term, l = mp.mpf(0), mp.mpf(1), 0
            eps = mp.mpf(10) ** (-(dps + EXTRA))
            while True:
                add = term / (s + 1 + l)
                tot += add
                if add < eps * tot:
                    break
                term *= xm
                l += 1
            val = math.factorial(s) * tot / hp._mpf(A + B) ** (s + 1)
        else:
            part = sum((Q(1, l) * x ** l for l in range(1, s + 1)), Q(0))
            val = math.factorial(s) / hp._mpf(B) ** (s + 1) * (mp.log(hp._mpf((A + B) / A)) - hp._mpf(part))
    return +val


@lru_cache(maxsize=None)
def im2_parts(j, k, A, B):
    """I(-2, j, k)/pi^2 = (16/n) (rational + c U(-1, s)) for j >= -1, k >= -1 (A, B as strings): returns
    (16/n times the rational part as fmpq, 16/n times c as fmpq, s); c = 1 for odd n, 0 for even n."""
    if j < -1 or k < -1:
        raise ValueError("im2 covers j >= -1, k >= -1")
    al, be = _q(A), _q(B)
    q, n = j + 1, k + 2
    rat = Q(0)
    for m in range(1, n + 1, 2):
        c = Q(math.comb(n, m))
        if n - m - 1 >= 0:
            rat += c * hp._W(n - m - 1, q + m, al, be)
        rat += c * hp._W(q + n - m, m - 1, be, al)
    pre = Q(16, n)
    return pre * rat, (pre if n % 2 == 1 else Q(0)), q + n


@lru_cache(maxsize=None)
def im2_exact(j, k, A, B):
    """I(-2, j, k)/pi^2 as an mpf at the current precision (A, B as strings), j >= -1, k >= -1."""
    rat, c, s = im2_parts(j, k, A, B)
    with mp.workdps(mp.mp.dps + EXTRA):
        v = hp._mpf(rat)
        if c != 0:
            v += hp._mpf(c) * u_m1(s, _q(A), _q(B))
    return +v


def integral(i, j, k, e, A, B):
    """he_pl2.integral, with I(-2, j, k) and I(i, -2, k) (e = 0, k >= -1, the other index >= -1) in closed form."""
    if e == 0 and k >= -1:
        if i == -2 and j >= -1:
            return im2_exact(j, k, A, B)
        if j == -2 and i >= -1:
            return im2_exact(i, k, B, A)
    return hp.integral(i, j, k, e, A, B)


# ------------------------------------------------------------------------------------------------------------------
# he_pl2's contraction with a registered function (PSI_FN), through `integral` above

@lru_cache(maxsize=None)
def contracted(name, fa, fb, i, j, k, e):
    """he_pl2.contracted with this file's `integral`."""
    tot = mp.mpf(0)
    for (ga, gb), mons in hp.PSI_FN[name]:
        A, B = str(fa + ga), str(fb + gb)
        for (p, q, s), v in mons:
            tot += v * (integral(i + p, j + q, k + s - 3, 2, A, B) if e == 2 else integral(i + p, j + q, k + s, 0, A, B))
    return tot


def fast_integral(f, name, e=0, extra=None):
    """he_pl2.fast_integral with this file's `contracted` (clear its cache whenever he_pl2.register is called)."""
    from pe import mul
    tot = mp.mpf(0)
    for (fa, fb), fm in f.items():
        terms = mul(fm, extra) if extra is not None else fm
        for (p, q, s), v in terms.items():
            if v != 0:
                tot += hp._mpf(v) * contracted(name, fa, fb, p, q, s, e)
    return tot


# ------------------------------------------------------------------------------------------------------------------
# Checks

PAIRS = [("6/5", "4"), ("5", "5"), ("4", "6/5"), ("1613/10", "7/5"), ("7/5", "1613/10"), ("2563", "13/5"),
         ("13/5", "2563"), ("43/2", "29/10")]


def check(ks=range(-1, 8), js=(-1, 0, 2), pairs=PAIRS):
    """Closed form against he_pl2.quad_I (relative), and the series form against the log form of U(-1, s) (relative)."""
    worst_q, worst_f = mp.mpf(0), mp.mpf(0)
    rows = []
    for A, B in pairs:
        t = time.time()
        wq = mp.mpf(0)
        for j in js:
            for k in ks:
                v = im2_exact(j, k, A, B)
                ref = hp.quad_I(-2, j, k, 0, A, B)
                wq = max(wq, abs(v - ref) / abs(ref))
        rows.append((A, B, wq, time.time() - t))
        worst_q = max(worst_q, wq)
        al, be = _q(A), _q(B)
        with mp.workdps(80):         # at the caller's 40 digits both round to the same number
            for s in range(0, 14):
                a, b = u_m1(s, al, be, "series"), u_m1(s, al, be, "log")
                worst_f = max(worst_f, abs(a - b) / abs(b))
    return rows, worst_q, worst_f


def check_mirror(pairs=PAIRS[:3]):
    """I(i, -2, k) through `integral` against he_pl2.quad_I (relative)."""
    w = mp.mpf(0)
    for A, B in pairs:
        for i in (-1, 0, 2):
            for k in (-1, 0, 3):
                w = max(w, abs(integral(i, -2, k, 0, A, B) - hp.quad_I(i, -2, k, 0, A, B)) / abs(hp.quad_I(i, -2, k, 0, A, B)))
    return w


def main():
    mp.mp.dps = hp.DPS
    t0 = time.time()
    rows, wq, wf = check()
    for A, B, w, sec in rows:
        print(f"A = {A:>8s}, B = {B:>8s}: max relative |closed form - quad_I| over j in (-1, 0, 2), k = -1..7: "
              f"{mp.nstr(w, 3)}  ({sec:.1f} s)", flush=True)
    print(f"all pairs: {mp.nstr(wq, 3)}; U(-1, s), s = 0..13, at 80 digits: max relative |series - log form| = {mp.nstr(wf, 3)}", flush=True)
    print(f"mirror I(i, -2, k) through integral(): max relative difference from quad_I {mp.nstr(check_mirror(), 3)}", flush=True)
    t = time.time()
    hp.quad_I.cache_clear()
    n = 0
    for j in range(-1, 6):
        for k in range(-1, 8):
            hp.quad_I(-2, j, k, 0, "1613/10", "7/5")
            n += 1
    tq = time.time() - t
    im2_exact.cache_clear()
    im2_parts.cache_clear()
    t = time.time()
    for j in range(-1, 6):
        for k in range(-1, 8):
            im2_exact(j, k, "1613/10", "7/5")
    print(f"timing, {n} integrals on (1613/10, 7/5): quad_I {tq:.1f} s, closed form {time.time() - t:.3f} s  "
          f"(total {time.time() - t0:.1f} s)", flush=True)


if __name__ == "__main__":
    main()
