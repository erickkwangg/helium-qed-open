"""W3c run 10 (blind checker): the k^(-3/2) terms of k P_L2 and the helium tail forms (NOTES.md section 18).

One computed test (the one-electron model, 9 solves at 60 digits, about 15 s); the others read the committed outputs of
he_pl2_ladder.py, he_own_d.py and hyd_e32.py. No helium value of E_L2 and no integral of helium rows over k.
"""
import math
import os
import re
import sys

import numpy as np
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_tail_model  # noqa: E402
import hyd_e32  # noqa: E402


def test_one_electron_trial_has_no_ln_k_over_k_three_halves():
    """psi = exp(-1.1 r) in -1/r (not an eigenstate, cusp 10 % off), own A, B, C, D fixed: with the next order
    (G + H ln k)/sqrt k allowed, F is below 1e-3 on k = 1e4 to 1e6; run 9's form E + F ln k gives a spurious F."""
    rows, D = hyd_e32.rows("1.1", "1", js=range(16, 25))
    (E, F, G, H), _ = hyd_e32.fit(rows, 16, 24, "EFGH")
    assert abs(F) < 1e-3
    assert abs(float(E) + 1.5063) < 5e-3
    assert 4.0 < float(H) < 5.5
    (E1, F1, _, _), _ = hyd_e32.fit(rows, 16, 24, "EF")
    assert float(F1) < -0.03                       # spurious: the true F is 0


def test_ladder_steps_grow_like_sqrt_k_and_scale_with_kappa_max():
    """Delta(k)/sqrt(k) is nearly the same at every k from 100 to 1e6 (it falls by 26 %, mostly below k = 1e3, and by
    less than 3 % from 1e4 to 1e6), for both steps, and the two steps are in the ratio of the top exponents (4) to within
    5 %: each ladder's error is about c0 sqrt(k)/kappa_max."""
    ks, rs = he_tail_model.ladder_rows(5)
    d1, d2, q = he_tail_model.steps(ks, rs)
    m = ks >= 100
    for d in (d1[m] / np.sqrt(ks[m]), d2[m] / np.sqrt(ks[m])):
        assert np.all(d > 0)
        assert d.max() / d.min() < 1.3
        top = d[ks[m] >= 1e4]
        assert top.max() / top.min() < 1.03
    assert np.all((q[m] > 4.10) & (q[m] < 4.20))


def test_extrapolated_rows_and_fit_forms():
    consts = he_tail_model.own_constants()[5]
    ks, rs = he_tail_model.ladder_rows(5)
    rich, ait = he_tail_model.extrapolated(rs)
    y = he_tail_model.k15_delta(ks, rich, consts)
    at = dict(zip(ks, y))
    assert abs(at[10000.0] - 180.493) < 0.01
    assert abs(at[30000.0] - 167.539) < 0.01
    assert at[300000.0] < 0                          # a second basis error, not tied to kappa_max, beyond 1e5
    m = (ks >= 100) & (ks <= 3000)
    p, _ = he_tail_model.fit("EF", ks[m], y[m])
    assert abs(p[1] + 12.97) < 0.02                  # run 9's F, reproduced on the extrapolated rows
    m = (ks >= 300) & (ks <= 10000)
    p, _ = he_tail_model.fit("EGHI", ks[m], y[m])
    assert p[1] == 0.0
    assert abs(he_tail_model.tail(p, 1e4) - 3.367) < 1e-3


def test_tail_formula_is_the_integral_of_the_form():
    p = (150.0, -3.0, -1500.0, 400.0, 2000.0)
    K = 1e4

    def f(u):                                        # k = e^u, integrand delta(k) dk = k^-1.5 value(k) k du
        k = math.exp(u)
        return he_tail_model.value(p, k) * k ** -0.5

    xs, ws = np.polynomial.legendre.leggauss(40)
    total = 0.0
    for a in np.arange(math.log(K), math.log(K) + 60, 2.0):
        total += sum(w * f(a + 1 + x) for x, w in zip(xs, ws))
    assert abs(total - he_tail_model.tail(p, K)) < 1e-9 * abs(total)


def test_hep_calibration_as_recorded():
    """hyd_e32_output.txt: on He+ with helium's k grid and windows, the F = 0 form with one more order (EGHI) gives the
    tail beyond 1e4 to within 0.5 % in every window, and run 9's form (EF) gives it 6 % or more too low."""
    text = open(os.path.join(HERE, "hyd_e32_output.txt"), encoding="utf-8").read()
    block = text.split("He+ (exact 1s, Z = 2) on helium's k grid")[1]
    pct = {}
    for m in re.finditer(r"k\s+(\d+)-\s*(\d+) (\w+)\s.*?tail 1e4\s+\S+ \(fit - true\s+\S+,\s+(\S+) %\)", block):
        pct[(int(m.group(1)), int(m.group(2)), m.group(3))] = float(m.group(4))
    assert len(pct) >= 25
    for (lo, hi, form), v in pct.items():
        if form == "EGHI":
            assert abs(v) <= 0.5
        if form == "EF":
            assert v <= -6.0


@pytest.mark.parametrize("form,ncol", [("EF", 2), ("EFG", 3), ("EGH", 3), ("EGHI", 4), ("EFGH", 4)])
def test_forms_have_the_stated_columns(form, ncol):
    k = np.array([100.0, 1000.0, 10000.0, 30000.0, 100000.0])
    assert len(he_tail_model.columns(form, k)) == ncol


def test_one_electron_ladder_error_and_the_constant_at_the_nucleus():
    """hyd_adjoint.py: the build with a = 1 is hyd_pl2's; between two truncations of the 96-function ladder (zeta_max
    6111 and 24580) the rows differ by c sqrt(k) (c the same at k = 1e3 and 1e5), and one added function
    r^0 exp(-3 r) Y_1, a constant times r-hat at the nucleus, makes the two truncations agree 1e4 times better."""
    import mpmath as mp
    import hyd_adjoint
    import hyd_pl2
    with mp.workdps(60):
        n, z0, g = hyd_pl2.LADDERS[2]
        lad = hyd_pl2.ladder(n, z0, g)
        H0, S0, v0, w0 = hyd_pl2.build(lad[:20], 1)
        H1, S1, v1, w1 = hyd_adjoint.build([(1, z) for z in lad[:20]], 1)
        assert max(abs(x - y) for x, y in zip(H0, H1)) < mp.mpf(10) ** -50
        assert max(abs(x - y) for x, y in zip(v0, v1)) + max(abs(x - y) for x, y in zip(w0, w1)) < mp.mpf(10) ** -50
        diffs = {}
        for extra in ((), ((0, mp.mpf(3)),)):
            bases = [hyd_adjoint.build([(1, z) for z in lad[:m]] + list(extra), 1) for m in (68, 75)]
            diffs[extra] = [hyd_adjoint.kp(bases[1], 1, k) - hyd_adjoint.kp(bases[0], 1, k) for k in ("1000", "100000")]
        d = diffs[()]
        c3, c5 = d[0] / mp.sqrt(1000), d[1] / mp.sqrt(100000)
        assert abs(c3 / c5 - 1) < 0.03
        assert abs(diffs[((0, mp.mpf(3)),)][1]) < 1e-4 * abs(d[1])
