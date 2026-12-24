"""W3c run 30: appendix A's printed D1 of P_L1 on psi for 2³S (helium/checks/w3c/he_d1.py; NOTES.md section 41).

Fast: the coefficients of he_d1.d1_parts on one-electron input (NOTES.md section 9's terms, each doubled by the
(1 <-> 2) term), section 9's one-electron sum, the closed-form r1^-2 integrals against he_d2's radial route, and the
stored output's parts against its totals. The averages on psi (minutes) and the second-order series (about half an hour)
are not rerun here.
"""
import os
import re
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_d1 as D  # noqa: E402
import he_pl2 as hp  # noqa: E402

OUT = os.path.join(HERE, "he_d1_output.txt")


@pytest.fixture(autouse=True, scope="module")
def _restore_state():
    """he_pl3_sub.use_exact_rm2 replaces he_pl2.quad_I and the tests set mpmath's precision; restore both, and empty
    the value caches (not keyed by precision, NOTES.md section 39), so later tests in the same process are not affected."""
    import flint
    dps, prec, quad = mp.mp.dps, flint.ctx.prec, hp.quad_I
    yield
    mp.mp.dps, flint.ctx.prec = dps, prec
    hp.quad_I = quad
    for f in (hp.integral, hp.quad_I, hp.contracted):
        if hasattr(f, "cache_clear"):
            f.cache_clear()


def test_one_electron_input_gives_section9_terms():
    """With every average that involves electron 2 or r set to zero and hydrogen-like 1s values for electron 1
    (Z = 2), each part is twice section 9's one-electron term (the (1 <-> 2) term), except E4 (<2/r> - 4E), which
    stands outside the bracket."""
    mp.mp.dps = 30
    z = mp.mpf(D.Z)
    l2z = mp.log(2 * z)
    keys = ("r1m1", "rm1", "r1m2", "r1m1_r2m1", "r1m1_rm1", "r1m3_reg", "r1m1_r2m2", "r1m1_rm2", "r1m2_r2m1",
            "r1m2_rm1", "r1m1_r2m1_rm1", "g1_r1m2", "g2_r1m2", "lap1_r1m1_lap2", "grad1_r1m1_B_grad2", "d0", "d1",
            "dp", "P1b", "P1c")
    av = {k: mp.mpf(0) for k in keys}
    av.update(E=-z ** 2 / 2, r1m1=z, r1m2=2 * z ** 2, r1m3_reg=-4 * z ** 3 * l2z, g1_r1m2=2 * z ** 4, d0=4 * z ** 3,
              P1c=4 * z ** 5)
    res = D.d1_parts(av, -z ** 4 / 8, 2 * 3 * z ** 6)
    p, z6 = res["parts"], z ** 6
    tol = mp.mpf(10) ** -20
    assert abs(p["(Z/r1)(E-V)^2"] - 2 * z6 * (-mp.mpf(7) / 4 - 4 * l2z)) < tol
    assert abs(p["-X1/2"] - 2 * z6 * (1 + 2 * l2z)) < tol
    assert abs(p["delta bracket"] - 2 * z6 * (-mp.mpf(15) / 2 + 9 * mp.log(2))) < tol
    assert abs(p["E4(<2/r> - 4E)"] + z6 / 4) < tol
    assert p["-p1^2 Z/r1 p2^2 / 2"] == 0 and p["tensor"] == 0
    assert res["pdp"]["(a) total L = 0"] == 0 and res["pdp"]["(b) l1 = 0"] == 0
    assert abs(res["pdp"]["no projection"] - 2 * z6 / 2) < tol      # (Z/2) <p pi d3 p> = Z^6/2 per electron
    assert abs(res["B1"] - mp.sqrt(2) * z ** 5 * 2) < tol and abs(res["C1"] - z6 * 2) < tol


def test_section9_one_electron_sum():
    import sympy as sp
    terms, tot = D.hydrogen_reading()
    z = sp.symbols("Z", positive=True)
    assert sp.simplify(sp.expand_log(tot - z ** 6 * (-sp.Rational(11, 2) + 7 * sp.log(2) - 2 * sp.log(z)),
                                     force=True)) == 0


@pytest.mark.parametrize("q,s", [(1, -1), (-1, 0)])
def test_closed_form_r1m2_meets_radial_route(q, s):
    """he_pl3_sub's closed form for r1^-2 integrals (used here) against he_d2's radial route (runs 6 and 20)."""
    import he_d2
    import he_pl3_sub
    mp.mp.dps = hp.DPS
    he_pl3_sub.use_exact_rm2()
    for A, B in (("5", "8/5"), ("33/10", "33/10"), ("8/5", "5")):
        a = hp.integral(-2, q, s, 0, A, B)
        b = he_d2.radial_I(-2, q, s, A, B)
        assert abs(a / b - 1) < mp.mpf(10) ** -28


def test_stored_output_parts_add_up():
    """Every omega_psi block of he_d1_output.txt: the parts add up to the printed D1, and the readings differ by the
    printed p d p terms."""
    text = open(OUT, encoding="utf-8").read()
    blocks = re.split(r"\n(?=omega_psi \d+ )", text)
    seen = 0
    for blk in blocks:
        if not blk.startswith("omega_psi"):
            continue
        parts = [float(x) for x in re.findall(r"^  part .{24} (-?[0-9.]+(?:e[-+]?\d+)?)\s*$", blk, re.M)]
        d1 = dict((k.strip(), (float(v), float(t))) for k, v, t in
                  re.findall(r"^  D1 (.{18}) (-?[0-9.]+)\s+\(p d p term (-?[0-9.e+-]+)\)", blk, re.M))
        assert len(parts) >= 6 and len(d1) == 3
        base = sum(parts)
        for name, (v, t) in d1.items():
            assert abs(v - (base + t)) < 1e-6 * max(1.0, abs(v)), name
        seen += 1
    assert seen >= 3


def test_stored_k_part_and_series_meet_run23():
    """The stored K part covers run 23's union key for key, and the E'_A of every solve in the stored series equals
    he_ea_output.txt's row of the same basis (the same stored b, the same solve) to all 12 printed digits."""
    import json
    rows = os.path.join(HERE, "he_ea_rows")
    with open(os.path.join(rows, "b_psi7_R10_8_D5.json")) as fh:
        b = json.load(fh)
    with open(os.path.join(rows, "kK_psi7_R10_8_D5.json")) as fh:
        k = json.load(fh)
    assert k["keys"] == b["keys"] and len(k["kK"]) == len(b["keys"]) == 472
    ea_text = open(os.path.join(HERE, "he_ea_output.txt"), encoding="utf-8").read()
    blk = ea_text.split("## python helium/checks/w3c/he_ea.py resp 7 10")[1].split("##")[0]
    ref = dict(re.findall(r"^  (F\(\d+; 8; D\d\))\s+N \d+\s+(-?[0-9.]+)", blk, re.M))
    text = open(OUT, encoding="utf-8").read().split("he_d1.py series 7")[1]
    mine = re.findall(r"^  (F\(\d+; 8; D\d\))\s+N \d+\s+E'_A (-?[0-9.]+)\s+T1 (-?[0-9.]+)", text, re.M)
    assert len(mine) == 10
    for label, ea, t1 in mine:
        assert ea == ref[label], label
        assert 203.0 < float(t1) < 203.1
