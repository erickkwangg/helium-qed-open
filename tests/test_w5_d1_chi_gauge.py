"""Tests of W5 stage D1 part 2, steps 4 and 4b (helium/w5/d1_chi_gauge.py, d1_chi_gauge_vertex.py): chi of
delta H_3 in a general covariant gauge (NOTES 45b, 46h item 2, 47). The rerun of the scripts is marked slow (about
8 minutes); the other tests are fast."""

import json
import pathlib
import shutil
import subprocess
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"

EPS = sp.Symbol("epsilon")
S = sp.symbols("s11 s22 s12 s13 s23")
s11, s22, s12, s13, s23 = S
Q1Q2 = s12 - s13 - s22 + s23


def load(name):
    return json.loads((W5 / name).read_text())


def sym(x):
    return sp.sympify(x, locals={"epsilon": EPS})


def form(d):
    return sp.expand(sum(sym(d["coefficients"][str(s)]) * s for s in S))


def test_committed_values_and_checks():
    g = load("d1_chi_gauge.json")
    c = g["checks"]
    # step 4 as produced: check 1's zero test (sp.expand) was not valid, and check 7 is gated on check 1 (NOTES 47c)
    assert len(c) == 9 and not g["all_checks_pass"]
    assert [k for k, v in c.items() if not v] == ["1_vertex_gauge_part_vanishes_through_s^6",
                                                  "7_chi(a)_equals_step_2b_chi_for_every_a"]
    # step 4b: the same vertex is zero under sp.cancel; chi(a) without the gate; all 5 checks pass
    v = load("d1_chi_gauge_vertex.json")
    assert v["all_checks_pass"] and len(v["checks"]) == 5
    assert all(v["vertex_gauge_part_zero_under_cancel"].values())
    assert v["step_4_test_expand_equals_zero"] == g["vertex_gauge_part"]["projections_vanish"]
    assert v["nonzero_single_terms_under_cancel"]["gamma"] >= 2 and v["nonzero_single_terms_under_cancel"]["P"] >= 2
    assert all(v["off_shell_control"]["zero_at_c=0"].values())
    for k in ("gamma", "P"):
        first = v["off_shell_control"]["first_nonzero"][k]
        assert first["lam_order"] == 2 and "c_v" in first["coefficient"]
    assert sp.simplify(sym(v["chi_general_gauge"]) - sym(v["chi_step_2b"])) == 0
    se = g["self_energy_gauge_part"]
    assert sym(se["dm_a"]) == 0 and sym(se["dZ_a"]) == 0
    assert all(g["pole_free"].values()) and all(g["ward_pattern"].values())
    assert g["combined_numerator_is_zero_through_lam^6"]
    # the four gauge parts, read back: B = SE = -G and V1 = V2 = +G at lam^0 and lam^2, so they sum to zero
    parts, G = g["gauge_parts"], g["G"]
    sign = {"B": -1, "V1": 1, "V2": 1, "SE": -1}
    for k, sg in sign.items():
        assert sp.simplify(sym(parts[k]["lam^0"]) - sg * sym(G["lam^0"])) == 0, k
        assert sp.simplify(form(parts[k]["lam^2"]) - sg * form(G["lam^2"])) == 0, k
        assert sym(parts[k]["lam^1"]) == 0 and sym(G["lam^1"]) == 0
    assert sp.simplify(sum(form(parts[k]["lam^2"]) for k in sign)) == 0
    assert all(sym(v) == 0 for v in g["gauge_parts_sum"].values())
    assert sym(G["lam^0"]) != 0 and form(G["lam^2"]) != 0
    # chi in every gauge is step 2b's committed chi
    chi_2b = sym(load("d1_chi_sym.json")["chi_exact_in_eps"])
    assert sp.simplify(sym(g["chi_general_gauge"]) - chi_2b) == 0
    assert sp.simplify(sym(g["chi_step_2b"]) - chi_2b) == 0
    # the off-shell control: the combined numerator is not zero, and its first nonzero order is recorded
    nc = g["negative_controls"]
    assert nc["external_legs_off_shell_combined_numerator_nonzero"]
    assert nc["off_shell_first_nonzero_lam_order_of_combined_numerator"] is not None
    assert "c_off" in nc["off_shell_combined_numerator_at_that_order"]


def J_gamma(a, b, e):
    """J(a, b) = Gamma(a + b - D/2) Gamma(D - 2a - b) / (Gamma(b) Gamma(D - a - b)), D = 4 - 2e, by mpmath, divided
    by Gamma(1 + e): written here from the formula, not imported from the engine."""
    Dn = 4 - 2 * e
    if b <= 0:
        return mp.mpf(0)
    return (mp.gamma(a + b - Dn / 2) * mp.gamma(Dn - 2 * a - b) / (mp.gamma(b) * mp.gamma(Dn - a - b))
            / mp.gamma(1 + e))


def test_G_at_lam0_from_gamma_functions():
    """G at lam^0: (1/4) int_J (1/8) Tr[(t+1) t (t-k+1) t (t+1)] / (k^4 (k^2 - 2 k.t)), the trace being 2 - k.t
    (Tr[a b] = 4 a.b). With 1/(kk^a B0^b) = (-1)^(a+b) J(a, b) and k.t = (kk - B0)/2 (B0 = kk - 2 k.t; scaleless
    integrals zero): G0 = (1/4) [-2 J(2, 1) - J(1, 1)/2]. Checked against the committed exact G0 at two values of eps."""
    G0 = sym(load("d1_chi_gauge.json")["G"]["lam^0"])
    mp.mp.dps = 30
    for e in (mp.mpf("0.137"), mp.mpf("-0.291")):
        ours = mp.mpf(str(sp.N(G0.subs(EPS, sp.Rational(str(e))), 40)))
        ref = (-2 * J_gamma(2, 1, e) - J_gamma(1, 1, e) / 2) / 4
        assert abs(ours - ref) < mp.mpf("1e-25") * max(1, abs(ref)), (e, ours, ref)


def test_self_energy_gauge_part_has_the_ward_form():
    """The gauge part of Sigma is -(p - 1) G'(p) (p - 1) with G'(p) = (1/4) int_J (p - k + 1)/(k^4 ((p - k)^2 - 1))
    = a(w) p + b(w) (k = (p - 1) - (p - k - 1); scaleless terms zero). So A_a = -[(2 + w) a - 2 b] and
    B_a = -[(2 + w) b - 2 (1 + w) a]. a and b are computed here in the rest frame p = r t, r = sqrt(1 + w), with a
    fresh integral table (Gamma functions, not the engine's): r a = (1/4) int_J (r - k.t)/(k^4 D), b = (1/4) int_J
    1/(k^4 D), 1/D = sum_m X^m / B0^(m + 1), X = 2 (r - 1) k.t - w."""
    se = load("d1_chi_gauge.json")["self_energy_gauge_part"]
    nw = len(se["A_series"]) - 1
    w, kk, kt, B0 = sp.symbols("w kk kt B0")

    def Jx(a, b):
        if b <= 0:
            return sp.Integer(0)
        # Gamma(a + b - 2 + eps) Gamma(4 - 2a - b - 2 eps) / (Gamma(b) Gamma(4 - a - b - 2 eps)) / Gamma(1 + eps)
        expr = (sp.gamma(a + b - 2 + EPS) * sp.gamma(4 - 2 * a - b - 2 * EPS)
                / (sp.gamma(b) * sp.gamma(4 - a - b - 2 * EPS) * sp.gamma(1 + EPS)))
        return sp.simplify(sp.gammasimp(expr))

    def integ(poly_kt, m):
        """int_J poly(kt) / (kk^2 B0^(1 + m)) with kt = (kk - B0)/2."""
        red = sp.expand(sp.expand(poly_kt).subs(kt, (kk - B0) / 2))
        tot = 0
        for (i, j), c in sp.Poly(red, kk, B0).terms():
            ipow, bpow = i - 2, 1 + m - j
            tot += c * (1 if (ipow + bpow) % 2 == 0 else -1) * Jx(-ipow, bpow)
        return tot

    r = sp.series(sp.sqrt(1 + w), w, 0, nw + 1).removeO()
    X = 2 * (r - 1) * kt - w

    def series(num):
        tot = 0
        for m in range(nw + 1):
            tot += integ(sp.expand(num * X ** m), m)
        tot = sp.expand(sp.series(sp.expand(tot) / 4, w, 0, nw + 1).removeO())
        return [sp.simplify(tot.coeff(w, n)) for n in range(nw + 1)]

    ra = series(r - kt)
    b = series(sp.Integer(1))
    rinv = sp.series(1 / sp.sqrt(1 + w), w, 0, nw + 1).removeO()
    a_ser = sp.expand(sum(ra[n] * w ** n for n in range(nw + 1)) * rinv)
    b_ser = sum(b[n] * w ** n for n in range(nw + 1))
    A_pred = sp.expand(-((2 + w) * a_ser - 2 * b_ser))
    B_pred = sp.expand(-((2 + w) * b_ser - 2 * (1 + w) * a_ser))
    for n in range(nw + 1):
        assert sp.simplify(A_pred.coeff(w, n) - sym(se["A_series"][n])) == 0, ("A", n)
        assert sp.simplify(B_pred.coeff(w, n) - sym(se["B_series"][n])) == 0, ("B", n)


@pytest.mark.slow
def test_rerun_reproduces(tmp_path):
    work = tmp_path / "helium" / "w5"
    work.mkdir(parents=True)
    for name in ("d1_chi_engine.py", "d1_chi_hard.py", "d1_chi_sym.py", "d1_chi_gauge.py", "d1_chi_hard.json",
                 "d1_chi_sym.json", "d1_chi_engine.json"):
        shutil.copy(W5 / name, work / name)
    r = subprocess.run([sys.executable, str(work / "d1_chi_gauge.py")], capture_output=True, text=True, timeout=1800)
    assert r.returncode == 1, r.stdout[-2000:] + r.stderr[-2000:]  # as committed: checks 1 and 7 fail (NOTES 47c)
    for name in ("d1_chi_gauge.json", "d1_chi_gauge_output.txt"):
        assert (work / name).read_text() == (W5 / name).read_text(), name
    shutil.copy(W5 / "d1_chi_gauge_vertex.py", work / "d1_chi_gauge_vertex.py")
    r = subprocess.run([sys.executable, str(work / "d1_chi_gauge_vertex.py")], capture_output=True, text=True,
                       timeout=900)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    for name in ("d1_chi_gauge_vertex.json", "d1_chi_gauge_vertex_output.txt"):
        assert (work / name).read_text() == (W5 / name).read_text(), name
