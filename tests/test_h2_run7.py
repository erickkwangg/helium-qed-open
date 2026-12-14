"""Tests for task H2, run 7: the Bethe-logarithm machinery (pseudo-states) and l1 of the nonrelativistic Bethe
logarithm for 2^3S.

Exact Slater-integral closed forms (F0(1s,1s) = 5/8, E1(2^3S) = 137/729, a numerical double integral), the gradient
source functions (SymPy), the pseudo-state sum rules at a small basis, hydrogenic ln k0 at the coarsest grid against
the literature within its known discretisation error, the first-order formula and angular-factor checks, the 2^3S
first-order run at the coarsest grid (exact D0 and E1, the <div Phi|psi0> identity), and the committed outputs
(about 1 minute in total).
"""

import importlib.util
import pathlib
import re
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def bl():
    return _load("bethe_log_ps")


@pytest.fixture(scope="module")
def b1z():
    return _load("bethe_log_1z")


def test_slater_closed_forms(b1z):
    mp.mp.dps = 50
    f0 = b1z.RL(b1z.prod(b1z.R1S, b1z.R1S), b1z.prod(b1z.R1S, b1z.R1S), 0)
    assert abs(f0 - mp.mpf(5) / 8) < mp.mpf(10) ** -40
    e1 = (b1z.RL(b1z.prod(b1z.R1S, b1z.R1S), b1z.prod(b1z.R2S, b1z.R2S), 0)
          - b1z.RL(b1z.prod(b1z.R1S, b1z.R2S), b1z.prod(b1z.R2S, b1z.R1S), 0))
    assert abs(e1 - mp.mpf(137) / 729) < mp.mpf(10) ** -40
    # K against a direct numerical double integral (L = 1, unequal exponents and powers)
    p1, a, p2, b, L = 1, mp.mpf("0.7"), 0, mp.mpf("2.3"), 1
    mp.mp.dps = 20
    num = mp.quad(lambda r1: mp.quad(lambda r2: r1 ** (p1 + 2) * mp.e ** (-a * r1) * r2 ** (p2 + 2) * mp.e ** (-b * r2)
                                     * min(r1, r2) ** L / max(r1, r2) ** (L + 1), [0, r1, mp.inf]), [0, mp.inf])
    val = b1z.K(p1, a, p2, b, L)
    mp.mp.dps = 50
    assert abs(num - val) < 1e-12 * abs(val)


def test_gradient_sources_sympy():
    """D_(l+1) = sqrt((l+1)/(2l+1))(R' - lR/r), D_(l-1) = sqrt(l/(2l+1))(R' + (l+1)R/r); the term lists in
    bethe_log_ps.STATES are these functions, and sum_l' int D^2 r^2 = <p^2> = 1/n^2, int D (h - eps) D = 2/n^3 (s)."""
    r = sp.symbols("r", positive=True)
    R = {"1s": 2 * sp.exp(-r), "2s": (1 - r / 2) * sp.exp(-r / 2) / sp.sqrt(2),
         "2p": r * sp.exp(-r / 2) / (2 * sp.sqrt(6))}
    D = {"1s": {1: sp.diff(R["1s"], r)}, "2s": {1: sp.diff(R["2s"], r)},
         "2p": {0: sp.sqrt(sp.Rational(1, 3)) * (sp.diff(R["2p"], r) + 2 * R["2p"] / r),
                2: sp.sqrt(sp.Rational(2, 3)) * (sp.diff(R["2p"], r) - R["2p"] / r)}}
    bl = _load("bethe_log_ps")
    for name, parts in D.items():
        n = int(name[0])
        eps = -sp.Rational(1, 2 * n * n)
        norm = sum(sp.integrate(f ** 2 * r ** 2, (r, 0, sp.oo)) for f in parts.values())
        assert sp.simplify(norm - sp.Rational(1, n * n)) == 0
        dd = 0
        for lp, f in parts.items():
            hf = -sp.diff(r ** 2 * sp.diff(f, r), r) / (2 * r ** 2) + lp * (lp + 1) * f / (2 * r ** 2) - f / r - eps * f
            dd += sp.integrate(sp.expand(f * hf * r ** 2), (r, 0, sp.oo))
            terms = bl.STATES[name]["sources"][lp]
            for r0 in ("0.1", "0.9", "3.7"):
                g = mp.fsum(c * mp.mpf(r0) ** j * mp.e ** (-a * mp.mpf(r0)) for (c, j, a) in terms)
                assert abs(sp.N(f.subs(r, sp.Rational(r0)), 40) - g) < 1e-30
        assert sp.simplify(dd - (sp.Rational(2, n ** 3) if name[1] == "s" else 0)) == 0


def test_pseudo_state_sum_rules_and_lnk0(bl):
    mp.mp.dps = 50
    out = bl.bethe_hydrogen(-5, 16, 1)
    assert abs(out["1s"]["D"] - 2) < mp.mpf(10) ** -35
    assert abs(out["2s"]["D"] - mp.mpf(1) / 4) < mp.mpf(10) ** -35
    assert abs(out["2p"]["D"]) < mp.mpf(10) ** -35
    for v in out.values():
        assert abs(v["p2_err"]) < mp.mpf(10) ** -35
    # literature ln k0 (Drake & Swainson 1990 values; the 1s one is YP10's c_0 for 1^1S): within the coarse-grid
    # discretisation error seen in bethe_log_ps_output.txt (a few 1e-4 at sub = 1)
    assert abs(out["1s"]["lnk0"] - mp.mpf("2.98412856")) < 2e-4
    assert abs(out["2s"]["lnk0"] - mp.mpf("2.81176989")) < 2e-4
    assert abs(out["2p"]["lnk0"] - mp.mpf("-0.03001671")) < 5e-4


def test_dk_formula_and_angular_factors():
    dk = _load("bethe_log_dk_check")
    fd, f = dk.dk_check(seed=1)
    assert abs(fd - f) < mp.mpf(10) ** -18 * abs(fd)
    fd, f = dk.dk_check(seed=4, support={0, 2, 5})
    assert abs(fd - f) < mp.mpf(10) ** -18 * (1 + abs(fd))
    fd, f = dk.dk_check(seed=1, wrong=True)
    assert abs(fd - f) > 0.1
    for k, v in dk.angular_checks().items():
        assert abs(v) < 1e-9, k


def test_first_order_coarse(b1z):
    mp.mp.dps = 50
    res = b1z.run(-5, 16, 1, verbose=False)
    assert abs(res["D0"] - mp.mpf(9) / 4) < mp.mpf(10) ** -35
    assert abs(res["E1"] - mp.mpf(137) / 729) < mp.mpf(10) ** -40
    assert res["idchk"] < mp.mpf(10) ** -35
    # coarse-grid values recorded in the committed output (sub = 1)
    txt = (H2 / "bethe_log_1z_output.txt").read_text()
    m = re.search(r"sub=1:.*?D1 = (\S+) .*?l1 = (\S+);", txt, re.S)
    assert m
    assert abs(res["D1"] - mp.mpf(m.group(1))) < 1e-9
    assert abs(res["l1"] - mp.mpf(m.group(2))) < 1e-9


def test_committed_outputs():
    txt = (H2 / "bethe_log_1z_output.txt").read_text()
    subs = re.findall(r"sub=(\d+):", txt)
    assert len(subs) >= 3
    d1 = [mp.mpf(x) for x in re.findall(r"D1 = (\S+) \(psi1", txt)]
    l1 = [mp.mpf(x) for x in re.findall(r"  l1 = (\S+);", txt)]
    # convergence: the finest D1 is closer to 2 delta_1 (run 1) than the coarsest, and within 1e-4
    target = 2 * mp.mpf("-0.2114836303")
    assert abs(d1[-1] - target) < abs(d1[0] - target)
    assert abs(d1[-1] - target) < 1e-4
    assert abs(l1[-1] - mp.mpf("0.02775943")) < 1e-3
    ps = (H2 / "bethe_log_ps_output.txt").read_text()
    assert "Helium-like leading order" in ps
    dk = (H2 / "bethe_log_dk_check_output.txt").read_text()
    assert "wrong variant" in dk


def test_range_output_and_fit_compare():
    txt = (H2 / "bethe_log_1z_range_output.txt").read_text()
    l1 = mp.mpf(re.search(r"  l1 = (\S+);", txt).group(1))
    l0 = mp.mpf(re.search(r"l0 = (\S+)", txt).group(1))
    assert abs(l1 - mp.mpf("0.0277583")) < 1e-7
    assert abs(l0 - mp.mpf("2.96497759")) < 1e-8  # YP10 c_0 (hydrogen theory), printed to 8 decimals
    fc = _load("bethe_log_fit_compare")
    rows = fc.fits(fc.HAND, fc.C0)
    c1s = sorted(r[2] for r in rows)
    assert c1s[0] < fc.L1_OURS < c1s[-1]
    assert abs(c1s[len(c1s) // 2] - fc.L1_OURS) < 1e-6
    fixed = fc.fits(fc.HAND, fc.C0, fc.L1_OURS)
    for (zmin, n, _, rms_f), (_, _, _, rms_free) in zip(fixed, rows):
        if n >= 5:
            assert rms_f < 3 * rms_free
    out = (H2 / "bethe_log_fit_compare_output.txt").read_text()
    assert "differing from the hand transcription: none" in out
