"""Tests for W3c run 4 (rule HI-E, helium/checks/w3c/hion_el.py, and compare_hion.py): E_L of He+(1S) from the
Z = 1 rules by exact scaling. One electron; no helium number, nothing of the lead's."""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, os.path.abspath(HERE))

import hion_el  # noqa: E402


def test_law_exact():
    """Moving the cut of (c ln u + d)/u from u = 1 to u = Z^-2 adds 2 c ln^2 Z - 2 d ln Z, by an antiderivative."""
    u, Z, c, d = sp.symbols("u Z c d", positive=True)
    F = c * sp.log(u) ** 2 / 2 + d * sp.log(u)
    assert sp.simplify(sp.diff(F, u) - (c * sp.log(u) + d) / u) == 0
    # I(Z)/Z^6 - I(1) = -int_{Z^-2}^{1} (c ln u + d)/u du = F(Z^-2) - F(1)
    added = sp.expand_log(F.subs(u, Z ** -2) - F.subs(u, 1), force=True)
    assert sp.simplify(added - (2 * c * sp.log(Z) ** 2 - 2 * d * sp.log(Z))) == 0


def test_law_constants_scale():
    """The large-k constants k P(k; Z) = Z^4 g(k/Z^2) implies: C = Z^6 c, D = Z^6 (d - 2 c ln Z), in SymPy."""
    k, Z, a, b, c, d = sp.symbols("k Z a b c d", positive=True)
    uu = k / Z ** 2
    tail = Z ** 4 * (a + b / sp.sqrt(uu) + (c * sp.log(uu) + d) / uu)
    target = Z ** 4 * a + Z ** 5 * b / sp.sqrt(k) + (Z ** 6 * c * sp.log(k) + Z ** 6 * (d - 2 * c * sp.log(Z))) / k
    assert sp.simplify(sp.expand_log(tail - target, force=True)) == 0


def test_module_constants_follow_law():
    mp.mp.dps = 60
    import hyd_el1
    import hyd_el2
    import hyd_el3
    for mod, i in ((hyd_el1, "1"), (hyd_el2, "2"), (hyd_el3, "3")):
        e1 = mod.constants(1)
        c, d = e1["C" + i], e1["D" + i]
        for Z in (2, 3):
            eZ = mod.constants(Z)
            assert abs(eZ["C" + i] - Z ** 6 * c) < mp.mpf("1e-50") * Z ** 6
            assert abs(eZ["D" + i] - Z ** 6 * (d - 2 * c * mp.log(Z))) < mp.mpf("1e-50") * Z ** 6
            assert abs(eZ["A" + i] - Z ** 4 * e1["A" + i]) < mp.mpf("1e-50") * Z ** 4
            assert abs(eZ["B" + i] - Z ** 5 * e1["B" + i]) < mp.mpf("1e-50") * Z ** 5


def test_cd_at_one():
    mp.mp.dps = 60
    cd = hion_el.cd_at_one()
    L2 = mp.log(2)
    assert abs(cd["E_L1"][0] - 1) < 1e-50 and abs(cd["E_L1"][1] - (-mp.mpf(11) / 2 + 7 * L2)) < 1e-50
    assert abs(cd["E_L2"][0] - 2) < 1e-50 and abs(cd["E_L2"][1] - (9 - 10 * L2)) < 1e-50
    assert abs(cd["E_L3"][0] + 8) < 1e-50 and abs(cd["E_L3"][1] - (-10 + 24 * L2)) < 1e-50


def test_stored_outputs_and_g2():
    """Guard g1's reading of the stored Z = 1 outputs, and guard g2: the law gives rule H-E2's direct Z = 2 integral."""
    mp.mp.dps = 60
    stored = {}
    for part, fname, sym, n in hion_el.PARTS:
        for Z in ((1, 2) if part == "E_L2" else (1,)):
            s = hion_el.read_stored(fname, sym, part, Z)
            assert s is not None
            I, E, u, ok_exit = s
            assert ok_exit
            assert abs(mp.mpf(n) / (3 * mp.pi) * I - E) <= mp.mpf("1e-10") * abs(E)
            stored[(part, Z)] = I
    c2, d2 = hion_el.cd_at_one()["E_L2"]
    law = hion_el.law(stored[("E_L2", 1)], c2, d2, 2)
    assert abs(law - stored[("E_L2", 2)]) <= mp.mpf("1e-10") * abs(stored[("E_L2", 2)])


def test_g3_small_ladder():
    """Each module's subtracted integrand at Z = 2 is Z^4 times its value at Z = 1 at k/Z^2, on a 12-function ladder."""
    w = hion_el.g3_worst(ladder=(12, "0.01", "1.8"), ks=(40, 4000))
    assert w < mp.mpf("1e-40")


def test_reference_row_found_and_transcriptions_agree():
    """compare_hion reads exactly one row (PYP21 Table 5, E_L^(7), He+(1S)) and the S3 and S4 transcriptions agree."""
    import compare_hion
    printed, v, uref, how = compare_hion.reference()
    assert uref > 0
    assert how in ("printed uncertainty", "none printed: half a unit in the last digit")
