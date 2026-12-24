"""W3c run 35: how the k integral passes the 2³S pole of 2³P (pole_prescription.py, hyd_pole.py, he_2p_pole.py,
he_2p_s_residue.py; NOTES.md section 48).

Fast: the SymPy identities (principal value for the simple pole, Hadamard's finite part, which is minus the
derivative of the principal value, for the double pole), the stored outputs, and the one-electron model on a small
basis: the deflated solves with PV + FP against the pseudostates differentiated by Richardson differences; the pole's
position on the shared 2³S and 2³P states at small basis sizes; R3c's po.py against the shared pstate.py (exact
matrices), and the pole's residue in the velocity and length forms at omega 4.
"""
import os
import re
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_2p_pole  # noqa: E402
import he_2p_s_residue  # noqa: E402
import hyd_pole  # noqa: E402
import pole_prescription  # noqa: E402


def test_prescription_identities_hold_exactly():
    assert pole_prescription.main() is True


def test_closed_forms_match_numeric_integrals():
    with mp.workdps(30):
        w, K = mp.mpf("0.042"), mp.mpf(3)
        # PV by symmetric excision (for f = k the excised part is exactly -2 e), FP by the epsilon form (c3), whose
        # error is O(e^2); e = 1e-12 loses the FP to cancellation at 30 digits (run 35's first try)
        e = mp.mpf("1e-6")
        pv = mp.quad(lambda k: k / (w - k), [0, w - e]) + mp.quad(lambda k: k / (w - k), [w + e, K])
        fp = (mp.quad(lambda k: k / (w - k) ** 2, [0, w - e]) + mp.quad(lambda k: k / (w - k) ** 2, [w + e, K])
              - 2 * w / e)
        assert abs(pv - hyd_pole.F_pv(w, K) - 2 * e) < mp.mpf("1e-15")
        assert abs(fp - hyd_pole.F_fp(w, K)) < mp.mpf("1e-15")


def test_model_paths_agree_on_a_small_basis():
    with mp.workdps(40):
        out = hyd_pole.run(dps=40, n=24, ns=12, npp=8, quiet=True, check_h=False)
        assert out["w"] > 0 and out["wlow"][1] < 0  # one s state below the reference state, the next above
        assert abs(out["Ba"] - out["Bb"]) < mp.mpf("1e-30")
        assert abs(out["dBa"] - out["dBb"]) < mp.mpf("1e-20")
        # the residues used for the closed forms are the Laurent coefficients of the undeflated rows at the pole
        assert abs(out["alpha_rows"] - out["alpha"]) < mp.mpf("1e-15")
        assert abs(out["beta_rows"] - out["beta"]) < mp.mpf("1e-15")
        # the FP term matters: without it the first-order term misses by far more than the paths' difference
        miss = out["dBa"] - (out["dBb"] - out["beta"] * hyd_pole.F_fp(out["w"], out["K"]))
        assert abs(miss) > mp.mpf("1e-3")


def test_stored_outputs():
    text = open(os.path.join(W3C, "pole_prescription_output.txt"), encoding="utf-8").read()
    assert "all residuals zero: True" in text
    text = open(os.path.join(W3C, "hyd_pole_output.txt"), encoding="utf-8").read()
    assert "(A) - (B) = 8.35e-51" in text and "(A) - (B) = 3.26e-25" in text and "ratio 1.0e+4" in text


def test_pole_position_rows_reproduce_the_stored_output():
    text = open(os.path.join(W3C, "he_2p_pole_output.txt"), encoding="utf-8").read()
    rows = he_2p_pole.main(omegas=(4, 5))
    for om, es, ep, w in rows:
        line = next(l for l in text.splitlines() if l.startswith(f"omega {om}:"))
        # midpoints only: the printed radius depends on flint's working precision, which earlier tests in the same
        # process may have changed (run 35's first full fast run failed on the radius string alone)
        stored = float(re.search(r"w = \[([-0-9.e]+) ", line).group(1))
        assert abs(float(w.mid()) - stored) < 1e-15
        assert w > 0.04 and w < 0.043  # 2³S below 2³P: the pole lies inside the k integral


def test_po_conventions_and_the_residue_at_omega_4():
    d1, d2 = he_2p_s_residue.ypp18_l0_weight()
    assert d1 == 0 and d2 == 0  # YPP18's (1/3)|<2³S|Psi_0>|^2 with its vector norm is the per-component residue
    (n, ds, dh), rows = he_2p_s_residue.main(omegas=(4,))
    assert n == 20 and ds == 0 and dh == 0  # S_po = 6 S_pstate, H_po = 6 H_pstate exactly
    r = rows[0]
    assert abs(r["rel"]) < 3e-3  # V + k0 L -> 0: the velocity source and the length element agree as the states converge
    text = open(os.path.join(W3C, "he_2p_s_residue_output.txt"), encoding="utf-8").read()
    c2_stored = float(re.search(r"c\^2 = \|<2³S\|P_z\|2³P_z>\|\^2 = \[([-0-9.e]+) ", text).group(1))
    rel_stored = float(re.search(r"\(V \+ k0 L\)/V = \[([-0-9.e]+) ", text).group(1))
    assert abs(float(r["c2"].mid()) - c2_stored) < 1e-12  # the first (omega 4) row of the stored output
    assert abs(float(r["rel"].mid()) - rel_stored) < 1e-5  # printed to three digits (0.00240)
