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


# --- added after rule HI-E's value was pushed (8881877) and compared (run 4) ---

def test_stored_output_matches_rule():
    """hion_el_output.txt is what rule HI-E prints from the stored Z = 1 outputs."""
    import re
    mp.mp.dps = 60
    res = hion_el.rule()
    assert all(res["guards"].values())
    text = open(os.path.join(HERE, "hion_el_output.txt"), encoding="utf-8").read()
    for part in ("E_L1", "E_L2", "E_L3"):
        m = re.search(rf"{part}\(He\+, 1S\) = (\S+)\s+u = (\S+)", text)
        assert abs(mp.mpf(m.group(1)) - res["parts"][part]["E"]) < mp.mpf("1e-8")
        assert abs(mp.mpf(m.group(2)) - res["parts"][part]["u"]) <= mp.mpf("5e-3") * res["parts"][part]["u"]  # 3 digits
    m = re.search(r"E_L\(He\+, 1S\) = (\S+)\s+u = (\S+)", text)
    assert abs(mp.mpf(m.group(1)) - res["E_L"]) < mp.mpf("1e-8")
    assert text.rstrip().endswith("exit 0")


def test_stored_comparison_matches_script(capsys):
    import compare_hion
    assert compare_hion.main() == 0
    out = capsys.readouterr().out
    stored = open(os.path.join(HERE, "compare_hion_output.txt"), encoding="utf-8").read()
    assert stored.rstrip().endswith("exit 0")
    assert out.rstrip() == stored.rstrip()[: -len("exit 0")].rstrip()
    assert "agree   (rule HI-E; PYP21 Table 5)" in out


def test_law_matches_pyp21_hydrogenic_formula():
    """PYP21 (arXiv:2103.01037v2, section Results, the unnumbered align after "as follows", source lines 683 to 685 of
    hea7lamb_v2.tex): E_L(He+, 1S) = (Z^6/pi) {beta + (5/3 + 22/3 ln 2) ln[Lambda/(Z alpha)^2] - ln^2[Lambda/(Z alpha)^2]},
    with Lambda -> alpha^2, so ln[...] = -2 ln Z. Rule HI-E's law gives Z^6 {beta/pi + sum_i p_i (2 c_i ln^2 Z
    - 2 d_i ln Z)}. The coefficients agree exactly with the rules' (L = 0 projected) D1 and D3; with the plain readings
    (D1 + 1/2, D3 + 3/5, NOTES.md sections 6 and 9) they would not."""
    Z = sp.symbols("Z", positive=True)
    l2 = sp.log(2)
    p = {1: sp.Rational(2, 3) / sp.pi, 2: sp.Rational(4, 3) / sp.pi, 3: sp.Rational(2, 3) / sp.pi}
    c = {1: 1, 2: 2, 3: -8}
    d = {1: -sp.Rational(11, 2) + 7 * l2, 2: 9 - 10 * l2, 3: -10 + 24 * l2}
    ours = sum(p[i] * (2 * c[i] * sp.log(Z) ** 2 - 2 * d[i] * sp.log(Z)) for i in (1, 2, 3))
    x = -2 * sp.log(Z)
    pyp21 = ((sp.Rational(5, 3) + sp.Rational(22, 3) * l2) * x - x ** 2) / sp.pi
    assert sp.simplify(sp.expand(ours - pyp21)) == 0
    d_plain = {1: d[1] + sp.Rational(1, 2), 2: d[2], 3: d[3] + sp.Rational(3, 5)}
    plain = sum(p[i] * (2 * c[i] * sp.log(Z) ** 2 - 2 * d_plain[i] * sp.log(Z)) for i in (1, 2, 3))
    assert sp.simplify(sp.expand(plain - pyp21)) != 0


def test_pyp21_beta_sign():
    """PYP21's text prints beta = beta_1 + beta_2 + beta_3 = 27.25990948 (no sign). Its Table 5 He+ row follows from the
    formula only with beta = -27.25990948, JCP05 Table I's L for 1S (jcp05_values.py): -785.10713 against the printed
    -785.107; +27.25990948 gives about +325.6."""
    import compare_hion
    import jcp05_values as j
    mp.mp.dps = 30
    printed, v, uref, how = compare_hion.reference()
    ref = mp.mpf(str(v))
    x = -2 * mp.log(2)
    rest = (mp.mpf(5) / 3 + mp.mpf(22) / 3 * mp.log(2)) * x - x ** 2
    L, _ = j.value(1, "L")
    assert L < 0
    with_minus = 64 / mp.pi * (L + rest)
    with_plus = 64 / mp.pi * (-L + rest)
    assert abs(with_minus - ref) <= mp.mpf(str(uref))
    assert abs(with_plus - ref) > 1000


def test_pdeltap_terms_on_hydrogen_2p():
    """NOTES.md section 12: the size of the p delta p terms on hydrogen 2p, where every reading keeps them. phi = N z
    exp(-Z r/2), normalized in SymPy; <p delta(r) p> = |grad phi(0)|^2 = Z^5/(32 pi). So (Z/2) pi <p delta p> in D1 is
    Z^6/64 and (3/20) <p 4 pi Z delta p> in D3 is 3 Z^6/160."""
    Z, r, th = sp.symbols("Z r theta", positive=True)
    N = sp.symbols("N", positive=True)
    norm = sp.integrate(sp.integrate((r * sp.cos(th)) ** 2 * sp.exp(-Z * r) * 2 * sp.pi * sp.sin(th) * r ** 2,
                                     (th, 0, sp.pi)), (r, 0, sp.oo))
    N2 = sp.simplify(1 / norm)
    assert sp.simplify(N2 - Z ** 5 / (32 * sp.pi)) == 0
    x, y, z = sp.symbols("x y z", real=True)
    rr = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    phi = N * z * sp.exp(-Z * rr / 2)
    grad0 = [sp.limit(sp.limit(sp.limit(sp.diff(phi, v), x, 0), y, 0), z, 0) for v in (x, y, z)]
    g2 = sp.simplify(sum(g ** 2 for g in grad0).subs(N, sp.sqrt(N2)))
    assert sp.simplify(g2 - Z ** 5 / (32 * sp.pi)) == 0
    assert sp.simplify(Z / 2 * sp.pi * g2 - Z ** 6 / 64) == 0
    assert sp.simplify(sp.Rational(3, 20) * 4 * sp.pi * Z * g2 - 3 * Z ** 6 / 160) == 0
