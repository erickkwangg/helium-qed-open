"""Tests of W5 stage D10 part 5, step 5b part 2b'' (helium/w5/d10_r2_em_identity.py): D5's dropped term of H_M2 and
D4's E_L2^C are one operator, alpha W^{ij} d^i d^j [alpha/r]_eps, with one radiative-photon integrand, in symbolic d;
they differ only in the radiative photon's region. All fast (the script takes about 10 s)."""

import json
import pathlib
import subprocess
import sys

import mpmath
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
D = sp.Symbol("d")
LOC = {k: sp.Symbol(k) for k in ("ln_mu", "ln_K", "lnq")}


def load(name):
    return json.loads((W5 / name).read_text())


def test_committed_checks_and_values():
    r = load("d10_r2_em_identity.json")
    assert r["all_checks_pass"] and all(r["checks"].values()) and len(r["checks"]) == 25
    target = 64 * sp.pi**3 * (1 - D) / D
    for key in ("P_kept", "P_D", "P_C"):
        assert sp.simplify(sp.sympify(r[key], locals={"d": D}) - target) == 0, key
    assert sp.sympify(r["conv"]) == -32 * sp.pi**2
    assert sp.sympify(r["exchange_in_units_of_halfW_kernel"]) == -1
    l2c = load("d4_l2c.json")["E_L2_C"]
    assert sp.simplify(sp.sympify(r["E_L2C_from_P_D"]["finite"], locals=LOC)
                       - sp.sympify(l2c["finite"], locals=LOC)) == 0
    assert sp.sympify(r["E_L2C_from_P_D"]["lnLambda_eps"]) == sp.Rational(l2c["lnLambda_eps"])
    ls = load("d10_r2_em_ls.json")
    assert sp.expand(sp.sympify(r["R2_dropped_from_identity"], locals=LOC)
                     - sp.sympify(ls["dropped_term_at_photon_mass"], locals=LOC)) == 0
    # the controls the script records must differ from the targets
    assert sp.simplify(sp.sympify(r["controls"]["P_D_ratio_1"], locals={"d": D}) - target) != 0


def test_second_route_from_the_definitions():
    """The two prefactors from the raw definitions, without the script's recipe: D5's measure e^4/(4 k1 k2), the
    dropped weight per unit of the B3 operator (-4/k1)(1/2)/k2^2, (d-1)/d, (1<->2) and the transform 4 pi alpha;
    D4's (2 alpha/pi) I_eps with I_eps = pi^2 (d-1)/d int k^-3 and alpha W d d [alpha/r] -> 2 (4 pi alpha)(-4 pi alpha)
    I_C. Then R2's transverse value at d = 3 from I_C(3) = 1/16, against the committed value; control I_C(3) = 1/8."""
    a = sp.Symbol("alpha", positive=True)
    k1, k2 = sp.symbols("k1 k2", positive=True)
    e2 = 4 * sp.pi * a
    drop = 2 * e2**2 / (4 * k1 * k2) * (-4 / k1) * sp.Rational(1, 2) / k2**2 * (D - 1) / D * 4 * sp.pi * a
    P_D = sp.simplify(drop * k1**2 * k2**3 / a**3)
    P_C = sp.simplify(2 * a / sp.pi * sp.pi**2 * (D - 1) / D * 2 * (4 * sp.pi * a) * (-4 * sp.pi * a) / a**3)
    assert sp.simplify(P_D - P_C) == 0
    ln_K, ln_mu = LOC["ln_K"], LOC["ln_mu"]
    rad = (ln_K - ln_mu + sp.log(2) - 1) / (2 * sp.pi**2)
    committed = sp.sympify(load("d10_r2_em_ls.json")["dropped_term_at_photon_mass"], locals=LOC)
    val = sp.expand(P_D.subs(D, 3) * rad * sp.Rational(1, 16) / sp.pi)
    assert sp.expand(val - committed) == 0
    assert sp.expand(P_D.subs(D, 3) * rad * sp.Rational(1, 8) / sp.pi - committed) != 0


def test_I_C_at_d3_by_quadrature():
    """I_C(q = 1) at d = 3: int d^3k/(2pi)^3 (1 - c^2)/(k^2 l^2), c = cos(k, q), l^2 = 1 + k^2 - 2 k c, which is
    (1/(4 pi^2)) int_0^oo dk int_-1^1 dc (1 - c^2)/(1 + k^2 - 2 k c), by direct quadrature (the singularity at k = 1,
    c = 1 is integrable): 1/16, the value D4 obtained by Feynman parameters and the coordinate route, and that the
    identity uses for R2."""
    with mpmath.workdps(20):
        def inner(k):
            return mpmath.quad(lambda c: (1 - c**2) / (1 + k**2 - 2 * k * c), [-1, 0, 1])
        val = mpmath.quad(inner, [0, mpmath.mpf(1) / 2, 1, 2, mpmath.inf]) / (4 * mpmath.pi**2)
    assert abs(val - mpmath.mpf(1) / 16) < 1e-9


def test_rerun_reproduces_committed_files(tmp_path):
    subprocess.run([sys.executable, str(W5 / "d10_r2_em_identity.py"), "--outdir", str(tmp_path)], check=True,
                   capture_output=True)
    for f in ("d10_r2_em_identity.json", "d10_r2_em_identity_output.txt"):
        assert (tmp_path / f).read_text() == (W5 / f).read_text(), f
