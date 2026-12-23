"""W3c run 14: rule HE-E2's estimator (he_el2.py; NOTES.md section 23). Fast: synthetic rows and the stored He⁺ test."""
import os
import re
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el2  # noqa: E402
import he_el2_rows  # noqa: E402


def test_fit_tail_exact_form():
    """Data that follow the EGHI form exactly give back its coefficients, and T equals the integral beyond K."""
    with mp.workdps(40):
        E, G, H, I = mp.mpf(180), mp.mpf(-300), mp.mpf(25), mp.mpf(900)
        ks = [mp.mpf(k) for k in (429, 749, 1334, 2333, 3867, 5887, 8019, 9584)]
        pts = [(k, E + (G + H * mp.log(k)) / mp.sqrt(k) + I / k) for k in ks]
        fit, T, rms = he_el2.fit_tail(pts)
        assert all(abs(a - b) < mp.mpf("1e-20") * (1 + abs(b)) for a, b in zip(fit, (E, G, H, I)))
        exact = mp.quad(lambda k: (E + (G + H * mp.log(k)) / mp.sqrt(k) + I / k) / k ** mp.mpf("1.5"), [he_el2.K, mp.inf])
        assert abs(T - exact) < mp.mpf("1e-15")
        assert rms < mp.mpf("1e-25")


def test_estimate_on_a_model():
    """Rows analytic at k = 0 with the large-k form A + B/sqrt k + (C ln k + D)/k + O(k^-1.5) and poles near the axis:
    Q0 + Q12 against the integral of the same integrand by mp.quad (tanh-sinh), below K."""
    with mp.workdps(40):
        A, B, C, D = mp.mpf(43), mp.mpf(-188), mp.mpf(133), mp.mpf(-53)
        poles = [(mp.mpf("0.042"), mp.mpf("0.9")), (mp.mpf("0.5"), mp.mpf("2")), (mp.mpf(30), mp.mpf("5"))]

        def kp(k):
            return (A + B / mp.sqrt(k + 1) + (C * mp.log(k + 1) + D) / (k + 1)
                    - sum(w * d / (d + k) ** 2 for d, w in poles))

        def integrand(k):
            r = kp(k) - A - B / mp.sqrt(k)
            return r - (C * mp.log(k) + D) / k if k >= 1 else r
        rows = {ks: kp(mp.mpf(ks)) for ks in he_el2.weights()}
        out = he_el2.estimate(rows, {"A": A, "B": B, "C": C, "D": D})
        ref = mp.quad(integrand, [0, mp.mpf("0.1"), 1]) + mp.quad(integrand, [1, 10, 100, 1000, 10 ** 4])
        assert abs(out["Q0"] + out["Q12"] - ref) < mp.mpf("1e-7")


def test_grid_strings_match():
    """he_el2.weights() and he_el2_rows.grid() name the same 36 nodes."""
    assert set(he_el2.weights()) == {k for _, _, k in he_el2_rows.grid()}
    assert len(he_el2.weights()) == 36


def test_stored_hep_output():
    """Run 14's He⁺ test: the estimator's I2 lies within its own u_tail of rule H-E2's I2, and Q0 equals rule H-E2's Q1."""
    text = open(os.path.join(W3C, "he_el2_hep_output.txt"), encoding="utf-8").read()
    diff = float(re.search(r"difference (\S+);", text).group(1))
    u_tail = float(re.search(r"u_tail on these rows (\S+)", text).group(1))
    assert abs(diff) < u_tail
    q0 = float(re.search(r"Q0 (\S+)", text).group(1))
    h2e = open(os.path.join(W3C, "hyd_el2_output.txt"), encoding="utf-8").read()
    q1 = float(re.search(r"Z = 2: I2 = \S+  \(Q1 = (\S+),", h2e).group(1))
    assert abs(q0 - q1) < 1e-9
