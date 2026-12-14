"""Tests for task N2 (helium/derivation/n2/): the alpha^7 formulas split by all-order group.

Exploratory (DEVIATIONS.md D-007). The bookkeeping is exact (SymPy); the numbers use H2's inputs (estimates).
"""

import importlib.util
import pathlib
import sys

import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
N2 = ROOT / "helium" / "derivation" / "n2"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def ng():
    return load("n2_groups_t", N2 / "n2_groups.py")


def test_identity_with_ypp23_leaves_no_alpha(ng):
    """YPP23 eq:2-4 minus PYP21's E_SE + E_VP + E_exch + E_rad2 + E_rad3 has no ln[(Z alpha)^-2] (it is E_L)."""
    d = sp.expand(ng.YPP_TOTAL - sum(ng.GROUPS.values()))
    assert sorted(m[0] for m, _ in sp.Poly(d, ng.Lz).terms()) == [0]
    rest = sp.expand(d - ng.Z**3 / (2 * sp.pi) * ng.S["betaL"] * ng.S["Q1"])
    assert sp.expand(rest.subs(ng.lnZ, 0)) == 0  # besides beta_L, E_L differs only by explicit ln Z terms


def test_vp_is_lnz_free_and_exch_lnz_structure(ng):
    assert all(k == 0 for k in ng.collect_lnz(ng.GROUPS["VP"]))
    ex = ng.collect_lnz(ng.GROUPS["exch"])
    assert sorted(ex) == [0, 1]
    S, Z, pi = ng.S, ng.Z, sp.pi
    expect = 2 * (-44 * Z * S["Q3"] + 12 * Z * S["Q18"] - 6 * Z * S["Q62"] + 31 * S["Q6T"] - 24 * S["Q10"]) / (45 * pi)
    assert sp.simplify(ex[1] - expect) == 0


def test_wrong_q57_split_breaks_vp(ng):
    """A deliberately wrong sign in YPP23's Q57 split leaves ln Z in the VP group: the check has teeth."""
    wrong = dict(ng.SUBS)
    wrong[ng.fm.Q["Q57"]] = ng.S["Qt57"] - 2 * ng.Z * ng.lnZ * ng.S["Q1"]
    vp = sp.expand(sp.sympify(ng.fm.VP_FIRST + ng.fm.VP_SEC).subs(wrong, simultaneous=True))
    assert any(k > 0 for k in ng.collect_lnz(vp))


def test_group_constants_2s(ng):
    x0 = {s: sp.Symbol(f"{s}_0") for s in ng.e70.SYMS if s not in (ng.S["B50"], ng.S["C40"])}
    x1 = {s: sp.Symbol(f"{s}_1") for s in ng.e70.SYMS if s not in (ng.S["B50"], ng.S["C40"])}
    unknown = [x0[ng.S["betaL"]], x1[ng.S["betaL"]], x0[ng.S["S_FS"]], x1[ng.S["S_FS"]]]
    vals0, vals1, unc = ng.asm.values("S", x0, x1)
    sub = {k: v for k, v in {**vals0, **vals1}.items() if k not in unknown}
    got = {}
    for g in ("VP", "exch"):
        c6, c5 = ng.expand_1z(sp.expand(ng.GROUPS[g].subs(ng.lnZ, 0)), x0, x1)
        for k in (0, 1):
            got[(g, k)] = ng.numeric(sp.expand(c5).coeff(ng.Lz, k), sub, unc, unknown)[0]
        if g == "exch":
            assert float(sp.expand(c6).subs(sub).subs({f: 0 for f in unknown})) == 0.0  # no Z^6 term
    assert got[("VP", 0)] == pytest.approx(0.057431660, abs=2e-9)
    assert got[("VP", 1)] == pytest.approx(0.008975637, abs=2e-9)
    assert got[("exch", 0)] == pytest.approx(0.221706000, abs=2e-9)
    assert got[("exch", 1)] == pytest.approx(-0.0708894205, abs=2e-9)  # RV1's assumed c71_N (H2 run 1)


def test_committed_outputs():
    text = (N2 / "n2_groups_output.txt").read_text()
    for s in ("powers of Lz in the difference D: [0]", "VP   : none", "T_VP = +0.057432", "T_N(E_exch) = +0.221706",
              "sum of the groups' Z^5 Lz coefficients = -0.482877; H2 run 4's c1^(7,1) = -0.482877",
              "needs beta_L1,cross in [+0.7771, +0.8888]", "needs beta_L1,cross in [+0.2466, +0.3024]"):
        assert s in text, s
    vp = (N2 / "n2_vp_data_output.txt").read_text()
    assert "E F3  free: 1, x, x^2, x^3     intercept +0.05646 +- 0.00202" in vp


def test_vp_data_fit_reproduces():
    """The VP-group fit with the VP share of c1^(8,1) subtracted (recomputed, not read)."""
    import numpy as np
    vd = load("n2_vp_data_t", N2 / "n2_vp_data.py")
    x, zz, L, y, u, c = vd.vp_points(vd.load_h1(), "2^3S_1")
    assert len(x) == 12 and round(zz[0]) == 10 and round(zz[-1]) == 40
    ye = y - 5 / 96 * (-0.211484) * x * L
    cf, sg, chi2 = vd.wls(np.array([np.ones_like(x), x, x**2, x**3]).T, ye, u)
    assert cf[0] == pytest.approx(0.05646, abs=1e-5)
    assert abs(cf[0] - 0.057431660) < sg[0]  # within one formal error of T_VP


def test_bethe_cross_split():
    """n2_bethe_cross.py at basis sub = 2 (about 20 s): run 7's total l1 is reproduced, the cross part of the
    denominator vanishes (4 pi <delta(r12)> = 0 for a triplet), and l1_cross has its converged value."""
    import mpmath as mp
    bc = load("n2_bethe_cross_t", N2 / "n2_bethe_cross.py")
    assert bc.check_split() < mp.mpf(10) ** -40
    r = bc.run(-5, 16, 2)
    assert abs(r["l1"] - mp.mpf("0.0282117220217")) < mp.mpf(10) ** -12  # bethe_log_1z_output.txt, sub = 2
    assert abs(r["N0_cross"]) < mp.mpf(10) ** -40 and abs(r["D1_cross"]) < mp.mpf(10) ** -40
    assert abs(r["l1_cross"] - mp.mpf("0.000171104235614")) < mp.mpf(10) ** -14  # output, sub = 2
    assert abs(r["l1_cross"] - mp.mpf("0.000171104151945")) < mp.mpf(10) ** -10  # converged (sub 3, 4, wide range)
