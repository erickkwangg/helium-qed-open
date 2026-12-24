"""W3c run 33: rule HE-E1's estimator and constants (he_el1.py; NOTES.md section 44). Fast: synthetic data, He⁺'s
cached exact rows (he_el1_rows/hep_z2_pl1.json) and psi's constants against run 32's stored values."""
import json
import os
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el1  # noqa: E402
import he_el2  # noqa: E402
import hep_el1_tail as ht  # noqa: E402


def test_efghi_exact_form_and_tail():
    """Rows whose y = k^1.5 R follows EFGHI exactly give back E..I on the 8 P2 nodes from k = 300, and T is the shape's
    integral beyond K (mpmath's quadrature)."""
    with mp.workdps(40):
        E, F, G, H, I = mp.mpf(1600), mp.mpf(-370), mp.mpf(-7800), mp.mpf(750), mp.mpf(17000)
        c = {"A1": mp.mpf(-34), "B1": mp.mpf(47), "C1": mp.mpf(66), "D1": mp.mpf(-132)}

        def shape(k):
            return E + F * mp.log(k) + (G + H * mp.log(k)) / mp.sqrt(k) + I / k
        R = {}
        for ks, (panel, w) in he_el2.weights().items():
            k = mp.mpf(ks)
            base = c["A1"] + (c["B1"] / mp.sqrt(k) + (c["C1"] * mp.log(k) + c["D1"]) / k if k > 0 else 0)
            R[ks] = (base + (shape(k) / k ** mp.mpf("1.5") if panel == "P2" else 0),)
        e = he_el1.estimate(R, c)
        assert e["n"] == 8
        assert all(abs(a - b) < mp.mpf("1e-12") * (1 + abs(b)) for a, b in zip(e["sol"], (E, F, G, H, I)))
        exact = mp.quad(lambda k: shape(k) / k ** mp.mpf("1.5"), [he_el1.K, mp.inf])
        assert abs(e["T"] - exact) < mp.mpf("1e-10")


def test_hep_error_and_u_cal():
    """On He⁺'s exact rows the rule's estimator misses rule HI-E's I1 by -0.0872 (section 42), and U_CAL covers twice it."""
    err = he_el1.hep()
    assert abs(err - mp.mpf("-0.08721")) < mp.mpf("5e-5")
    assert 2 * abs(err) <= mp.mpf(he_el1.U_CAL)


def test_slopes_do_not_depend_on_rows():
    """The estimator is linear: its answer to each constant is section 42's and the same for other rows."""
    with mp.workdps(30):
        R, c = ht.rows(), ht.constants()
        s1 = he_el1.slopes(R, c)
        R2 = {k: (v[0] + mp.mpf("0.01") * mp.log(1 + mp.mpf(k)),) for k, v in R.items()}
        s2 = he_el1.slopes(R2, c)
        ref = {"A1": -1.654e5, "B1": -1226.4, "C1": -99.70, "D1": -14.478}
        for name in ref:
            assert abs(s1[name] / ref[name] - 1) < 2e-3
            assert abs(s1[name] - s2[name]) < mp.mpf("1e-15") * abs(s1[name])


def test_psi_constants_meet_run32():
    """A1, B1(psi), C1(psi) and D1,pr of S(5), S(6), S(7) by the rule's code equal run 32's (NOTES.md section 43, from the
    same stored A1 parts), and g is section 43's: 0.0085 on S(7) plus the measured differences."""
    st = json.load(open(os.path.join(W3C, "he_el1_rows", "d1_gap_half7.json")))
    ref = {5: ("-33.98617825", "46.9303906", "66.3633865", "-132.180658"),
           6: ("-33.98925755", "46.9294720", "66.3688001", "-132.163416"),
           7: ("-33.98893582", "46.9295041", "66.3679894", "-132.164551")}
    for om, (a, b, cc, d) in ref.items():
        c = he_el1.psi_constants(om, st[str(om)])
        assert abs(c["A1"] - mp.mpf(a)) < mp.mpf("1e-8")
        assert abs(c["B1"] - mp.mpf(b)) < mp.mpf("1e-7")
        assert abs(c["C1"] - mp.mpf(cc)) < mp.mpf("1e-7")
        assert abs(c["D1pr"] - mp.mpf(d)) < mp.mpf("1e-6")
        assert abs(c["D1"] - c["D1pr"] - c["g"]) < mp.mpf("1e-25")
    assert he_el1.psi_constants(7, st["7"])["g"] == mp.mpf("0.0085")
    assert abs(he_el1.psi_constants(5, st["5"])["g"] - mp.mpf("0.15332")) < mp.mpf("1e-12")
