"""W3c run 21: rule HE-E3's estimator (he_el3.py; NOTES.md section 31). Fast: synthetic data, He⁺'s cached exact rows
and the constants against the stored outputs they were copied from."""
import os
import re
import sys

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el3  # noqa: E402


def test_fit_with_offset_exact_form():
    """Data that follow EGHI + delta0 k^1.5 exactly give back the coefficients; T is the EGHI part beyond K only."""
    with mp.workdps(40):
        E, G, H, I, d0 = mp.mpf(-4300), mp.mpf(-4500), mp.mpf(3100), mp.mpf(14000), mp.mpf("5.2e-4")
        ks = [mp.mpf(k) for k in (429, 749, 1334, 2333, 3867, 5887, 8019, 9584)]
        pts = [(k, E + (G + H * mp.log(k)) / mp.sqrt(k) + I / k + d0 * k ** mp.mpf("1.5")) for k in ks]
        sol, T, rms = he_el3.fit_tail(pts)
        assert all(abs(a - b) < mp.mpf("1e-15") * (1 + abs(b)) for a, b in zip(sol, (E, G, H, I, d0)))
        exact = mp.quad(lambda k: (E + (G + H * mp.log(k)) / mp.sqrt(k) + I / k) / k ** mp.mpf("1.5"), [he_el3.K, mp.inf])
        assert abs(T - exact) < mp.mpf("1e-12")
        assert rms < mp.mpf("1e-15")


def test_hep_estimator_and_u_cal():
    """On He⁺'s exact rows (cached, he_el3_rows/hep_z2.json) the estimator meets rule H-E3's scaled I3 within u_cal/2,
    as the rows are and with an added offset 5e-4 k/(k + 6); the fitted offset is 0 and 5e-4 to 2e-6."""
    out, u_cal = he_el3.hep()
    assert all(abs(v) <= mp.mpf(he_el3.U_CAL) / 2 for v in out.values())
    assert u_cal <= mp.mpf(he_el3.U_CAL)
    rows, ex = he_el3.hep_rows()
    with mp.workdps(40):
        c = he_el3.hep_constants(ex)
        assert abs(he_el3.estimate(rows, c)["d0"]) < mp.mpf("1e-6")
        r2 = {k: v + mp.mpf("5e-4") * mp.mpf(k) / (mp.mpf(k) + 6) for k, v in rows.items()}
        assert abs(he_el3.estimate(r2, c)["d0"] - mp.mpf("5e-4")) < mp.mpf("2e-6")


def test_hep_rows_cover_the_grid():
    rows, _ = he_el3.hep_rows()
    assert set(rows) == set(he_el3.weights())
    assert len(rows) == 36


def test_constants_match_stored_outputs():
    """CONSTANTS and ALT are the values printed in he_a3_own_output.txt and he_d3_own_output.txt."""
    a3 = open(os.path.join(W3C, "he_a3_own_output.txt")).read()
    d3 = open(os.path.join(W3C, "he_d3_own_output.txt")).read()
    for om in (5, 6, 7):
        block = a3.split(f"omega_psi {om}  E")[1].split("omega_psi")[0]
        assert he_el3.CONSTANTS[om]["A3"] in re.findall(r"A3\(psi\) (-?[\d.]+)", block)[-1:]
        line = [x for x in d3.split("\n") if re.match(rf"\s+{om}\s+D3 one kappa", x)][0]
        nums = dict(re.findall(r"(D3 per part|B3 per part|2 sqrt2 S|D3 one kappa) (-?[\d.]+)", line))
        assert he_el3.CONSTANTS[om]["D3"] == nums["D3 per part"]
        assert he_el3.CONSTANTS[om]["B3"] == nums["B3 per part"]
        assert he_el3.ALT[om]["B3"] == nums["2 sqrt2 S"]
        assert abs(mp.mpf(he_el3.ALT[om]["D3"]) - mp.mpf(nums["D3 one kappa"])) < mp.mpf("1e-6")
        g0 = d3.split(f"psi omega {om} (N_psi")[1].split("grid 1")[0]
        c3 = re.search(r"C3\s+(-?[\d.]+)", g0).group(1)
        cz = re.search(r"C3 \+ 2 Z S\s+(-?[\d.e-]+)", g0).group(1)
        assert he_el3.CONSTANTS[om]["C3"] == c3
        assert abs(mp.mpf(he_el3.ALT[om]["C3"]) - (mp.mpf(c3) - mp.mpf(cz))) < mp.mpf("1e-12")
        assert he_el3.ALT[om]["A3"] == re.search(r"A3\s+(-?[\d.]+)", g0).group(1)
