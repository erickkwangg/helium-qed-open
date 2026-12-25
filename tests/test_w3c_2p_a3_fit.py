"""W3c run 62: he_2p_a3_fit.py (NOTES.md section 75), the fits of Φ's own A3 and D3 of P_L3 for 2³P to the rows, with
appendix C's B3 and C3 on Φ. Fast: the constants are appendix B's B_2 times the exact ratios (B3 = -2 B_2, C3 = sqrt 2 Z
B_2), and the window fits recover A3 to D3 from synthetic rows of the large-k form exactly; the stored output's fitted
A3 are read back.
"""
import json
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_a3_fit as F  # noqa: E402


def test_constants_are_appendix_b_times_exact_ratios():
    mp.mp.dps = 40
    d = json.load(open(F.CONSTANTS, encoding="utf-8"))
    for om in ("3", "6", "7"):
        c = F.constants(int(om))
        B2, rho = mp.mpf(d[om]["B2"]), mp.mpf(d[om]["rho"])
        # appendix C over appendix B: (2 sqrt 2 Z^2) / (-sqrt 2 Z^2) = -2 and (-2 Z^3) / (-sqrt 2 Z^2) = sqrt 2 Z
        assert c["B3"] == -2 * B2 and abs(c["C3"] - mp.sqrt(2) * 2 * B2) < mp.mpf("1e-35")
        assert abs(c["B3own"] / c["B3"] - 1 - rho) < mp.mpf("1e-35")
        # B_2 of a 2³P state is near -179 (he_2p_b2), so B3 near 358
        assert 355 < c["B3"] < 360


def test_window_fits_recover_synthetic_constants():
    mp.mp.dps = 40
    A3, B3, C3, D3, E, Fc = mp.mpf("-47.4"), mp.mpf("357.9"), mp.mpf("-506.2"), mp.mpf(830), mp.mpf(-900), mp.mpf(40)
    rows = {k: A3 + B3 / mp.sqrt(k) + C3 * mp.log(k) / k + D3 / k + (E * mp.log(k) + Fc) / mp.mpf(k) ** 1.5
            for k in F.KS}
    c = dict(B2=-B3 / 2, rho=mp.mpf(0), B3=B3, C3=C3, B3own=B3, C3own=C3)
    out = F.fits(rows, c, A3)
    assert out["win"] and out["winb"]
    for w, x1, x0 in out["win"]:
        assert abs(x1[0] - A3) < mp.mpf("1e-25") and abs(x1[1] - D3) < mp.mpf("1e-18")
    for w, x in out["winb"]:
        assert abs(x[1] - B3) < mp.mpf("1e-20")


def test_stored_output_has_both_ladders():
    path = os.path.join(HERE, "..", "helium", "checks", "w3c", "he_2p_a3_fit_output.txt")
    text = open(path, encoding="utf-8").read()
    heads = re.findall(r"^== python he_2p_a3_fit\.py (.*)$", text, flags=re.M)
    assert "3 5 10 40 160 640 2560 10240 40960 163840" in heads
    assert "3 5 10 40 160 640 2560 10240 40960 163840 655360" in heads
    # every window's A3 (B3, C3 of Phi) is a number near -47.3
    a3 = [mp.mpf(m) for m in re.findall(r"^  \[[0-9, ]+\]\s+(-4[67]\.[0-9]+)\s", text, flags=re.M)]
    assert len(a3) >= 2 * 8 and all(-47.6 < x < -47.1 for x in a3)


def test_stored_parser_merges_blocks_and_catches_disagreement(tmp_path):
    """Run 63: stored() reads both files' row blocks, merges one (omega, ladder) and refuses a disagreement."""
    mp.mp.dps = 40
    a = tmp_path / "a.txt"
    b = tmp_path / "b.txt"
    a.write_text("== he_2p_a3_fit.rows(5, 5 10 40, ks = 256, 1024)\n"
                 "  bases Fo 1, Do 1; A3_N = [-47.25 +/- 1e-11]; built in 1 s\n"
                 "  k = 256: k R_N/10 = -32.5 (1 s)\n  k = 1024: k R_N/10 = -38.75 (1 s)\n"
                 "== python he_2p_a3_fit.py density\n  k = 4096: k R_N/10 = -1 (1 s)\n", encoding="utf-8")
    b.write_text("== python he_2p_sub_rows.py fastrows 5 5 10 40 (fprec 384)\n"
                 "  Fo (1 functions; built in 1 s): A3_N part [-19.0 +/- 1e-12] (est 0)\n"
                 "  A3_N = [-47.25 +/- 2e-11] (T parts [-41.0 +/- 1e-9]); built in 1 s\n"
                 "  k = 0: -R_N/10 = [2.0 +/- 1e-15] (T [3.0 +/- 1e-15]); k R_N/10 = 0; max est 1e-100\n"
                 "  k = 1/10: -R_N/10 = [2.0 +/- 1e-15]; k R_N/10 = [-0.2 +/- 1e-15]; max est 1e-100\n"
                 "  k = 1000: -R_N/10 = [0.0386 +/- 1e-17] (T [0.03 +/- 1e-14]); k R_N/10 = [-38.6 +/- 3e-11]; max\n",
                 encoding="utf-8")
    st = F.stored((str(a), str(b)))
    assert list(st) == [(5, ("5", "10", "40"))]
    assert st[(5, ("5", "10", "40"))] == {"A3N": mp.mpf("-47.25"), 256: mp.mpf("-32.5"), 1024: mp.mpf("-38.75"),
                                          1000: mp.mpf("-38.6")}
    b.write_text("== python he_2p_sub_rows.py fastrows 5 5 10 40 (fprec 384)\n  A3_N = [-47.26 +/- 2e-11] (T\n",
                 encoding="utf-8")
    try:
        F.stored((str(a), str(b)))
        assert False, "a disagreement must raise"
    except ValueError:
        pass


def test_density_table_reproduces_section_75():
    """Run 63: density() on the stored rows gives section 75's items 4, 5 and 7 (and section 76's same-reach A3_N)."""
    mp.mp.dps = 40
    res = F.density(show=False)
    s3, s4 = res["r2r4"][3], res["r2r4"][4]
    for k, v in {256: "-0.0242", 1024: "-0.0383", 4096: "-0.0524", 16384: "-0.0622", 65536: "-0.0682",
                 1048576: "-0.0719"}.items():
        assert abs(s3[k] - mp.mpf(v)) < mp.mpf("6e-5") and res["mark"][(3, k)] == "+"
    assert abs(s3["A3N"] - mp.mpf("-0.085212")) < mp.mpf("1e-6") and (3, "A3N") not in res["mark"]
    for k, v in {256: "-0.0125", 1024: "-0.0238", 4096: "-0.0401", 16384: "-0.0494", 65536: "-0.0560",
                 "A3N": "-0.0684"}.items():
        assert abs(s4[k] - mp.mpf(v)) < mp.mpf("6e-5")
    for k, v in {256: "0.52", 1024: "0.62", 4096: "0.77", 16384: "0.80", 65536: "0.82"}.items():
        assert abs(res["ratio"][4][k] - mp.mpf(v)) < mp.mpf("6e-3")
    h3 = res["halfr2"][3]
    assert abs(h3[256] - mp.mpf("-2.39e-4")) < mp.mpf("6e-7") and abs(h3["A3N"] - mp.mpf("-0.002044")) < mp.mpf("1e-6")


def test_a3_error_is_absorbed_by_the_offset_but_b3_error_is_not():
    """Run 63: on rule HE-E3's stored 2³S rows, an error dA in A3 moves delta0 by -dA and I3 by exactly -dA (the
    panels' weights integrate constants to 1e-18), and leaves T; the same relative error in B3 moves I3 by far more."""
    mp.mp.dps = 40
    for dA, dI, dd0, dT, dIB in F.a3_shift(("1e-2", "-1e-1"), show=False):
        assert abs(dI + dA) < mp.mpf("1e-15") * abs(dA)
        assert abs(dd0 + dA) < mp.mpf("1e-30") and abs(dT) < mp.mpf("1e-30")
        assert abs(dIB) > 1000 * abs(dA)


def test_b3_free_on_five_spread_nodes():
    """Run 63: B3 fitted on the five k of W5. On omega 3's R2 rows it matches section 75's window fits (356.36 to
    356.59); on omega 4's R2 rows it meets appendix C's B3 times 1 + rho to 1e-4; ratio-4 rows miss by over 0.5 %."""
    mp.mp.dps = 40
    out = F.b3_free(show=False)
    b3, _, own3, _ = out[(3, F.R2)]
    assert 356.3 < b3 < 356.6 and -0.0020 < own3 < -0.0017
    assert abs(out[(3, F.HALF)][0] - b3) < mp.mpf("0.01")
    assert abs(out[(4, F.R2)][2]) < mp.mpf("1e-4")
    assert out[(4, F.R4)][2] < -0.005


def test_bcd_slopes_of_the_estimator():
    """Run 63: on rule HE-E3's stored 2³S rows, I3 is linear in B3, C3 and D3 with slopes about -304, -62 and -11.5,
    and D3 + 1 raises the fit's rms about twelvefold."""
    mp.mp.dps = 40
    out, rms0 = F.bcd_slopes(show=False)
    assert abs(out["B3"][0] + 304.4) < 1 and abs(out["C3"][0] + 62.09) < 0.1 and abs(out["D3"][0] + 11.46) < 0.05
    assert out["D3"][1] > 10 * rms0
