"""W3b item 1, first step (run 3, exploratory): the B/sqrt(k) term of E_L3's label pieces from where the two
electrons meet (helium/w3/el3_tail_form.py). The constant is derived, not tested on rows: these tests pin the
derivation, check its angular integrals by an independent numerical route, and pin our own number for 2^3S."""
import json
import math
import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))
import el3_tail_form as e3  # noqa: E402

pytestmark = pytest.mark.slow          # about 35 s in all (SymPy on 30 components, sphere integrals, one small state)


def test_leading_forms_of_both_labels():
    checks = e3.leading_forms()
    assert len(checks) == 12 and all(checks.values()), checks


def test_the_parts_of_degree_minus_one_cancel_in_the_sum_over_the_electrons():
    """S_1 + S_2, u_1 + u_2 and v_1 + v_2 have no part of degree -1 on the model: the whole response has no such
    term from where the electrons meet. Each label alone has one."""
    src = e3.model_sources()
    for n in range(3):
        for e1, e2 in zip(src[1][n], src[2][n]):
            parts, clean = e3.degree_parts(e1 + e2)
            assert clean and all(p == 0 for p in parts)
    alone = [e3.degree_parts(e)[0][2] for e in src[1][2]]
    assert any(p != 0 for p in alone)
    # v_1 + v_2 is zero identically: the electron-electron force drops out of v = -(grad_1 V + grad_2 V) psi
    assert all(sp.simplify(e1 + e2) == 0 for e1, e2 in zip(src[1][2], src[2][2]))


def test_coefficients():
    forms = e3.cached_coefficients()["forms"]
    assert e3.cached_coefficients()["radial integral times sqrt(k)"] == sp.pi / 2
    assert forms["c(s, s)"] == (98 * sp.pi / 45, 2 * sp.pi / 15, True)
    assert forms["c(U, w)"] == (104 * sp.pi / 15, -4 * sp.pi / 5, True)
    assert forms["B_ee density"] == (22 * sp.pi / 15, -2 * sp.pi / 5, True)
    assert e3.s_state_factor() == sp.Rational(4, 15)


def test_angular_integrals_by_numerical_quadrature():
    """An independent route to c(s, s) and c(U, w): Gauss-Legendre in cos(theta) and a uniform rule in phi, in
    floating point, for one generic pair of vectors a, b, with the transform written out by hand here."""
    a = np.array([0.3, -1.1, 0.7])
    b = np.array([1.3, 0.4, -0.9])
    xs, ws = np.polynomial.legendre.leggauss(24)
    phis = (np.arange(48) + 0.5) * (2 * math.pi / 48)
    tot_ss = tot_uw = 0.0
    for c, w in zip(xs, ws):
        s = math.sqrt(1 - c * c)
        for ph in phis:
            q = np.array([s * math.cos(ph), s * math.sin(ph), c])
            ft = 4 * math.pi * (a - 2 * q * (q @ a))                    # F[r (a.r)/r^3] q^2
            m = np.outer(ft, b)
            st = 0.5 * (m + m.T) - np.trace(m) * np.eye(3) / 3
            u = 2 * (b @ b) * ft - b * (b @ ft)
            weight = w * (2 * math.pi / 48)
            tot_ss += weight * np.sum(st * st)
            tot_uw += weight * (u @ ft)
    pref = (1 / (2 * math.pi)**3) * (math.pi / 2)
    asq, bsq, ab = a @ a, b @ b, a @ b
    want_ss = 98 * math.pi / 45 * asq * bsq + 2 * math.pi / 15 * ab**2
    want_uw = 104 * math.pi / 15 * asq * bsq - 4 * math.pi / 5 * ab**2
    assert abs(pref * tot_ss / want_ss - 1) < 1e-12
    assert abs(pref * tot_uw / want_uw - 1) < 1e-12
    # B_ee's density, and its value for a parallel to b (an S state): (4/15) 4 pi a^2 b^2
    dens = (-6 * pref * tot_ss + 4 * pref * tot_uw) / 10
    assert abs(dens / (22 * math.pi / 15 * asq * bsq - 2 * math.pi / 5 * ab**2) - 1) < 1e-12
    assert abs((22 * math.pi / 15 - 2 * math.pi / 5) / (4 * math.pi) - 4 / 15) < 1e-15


def test_the_transform_of_the_lead_form_is_a_reflection():
    """F[r (a.r)/r^3] q^2 = 4 pi (1 - 2 qhat qhat) a has the length 4 pi |a| in every direction (SymPy)."""
    _, ft, _ = e3.tf.transforms()
    assert sp.trigsimp(sp.expand((ft.T * ft)[0] - 16 * sp.pi**2 * (e3.AV.T * e3.AV)[0])) == 0


def test_known_case_at_a_nucleus():
    """The same recipe where one electron meets the nucleus reproduces YPP18's B_3 (arXiv:1808.00806v3, line 1084 of
    bethe_rel_v4.tex): 8 sqrt(2) pi Z^2 psi0^2 per nucleus-electron pair, and for a hydrogen-like 1s state the value
    that hydrogen_el.py holds (run 1 checked it against the exact one-electron response by a free fit)."""
    kc = e3.known_case_nuclei()
    assert len(kc["checks"]) == 4 and all(kc["checks"].values()), kc["checks"]
    assert kc["radial integral times sqrt(k)"] == sp.sqrt(2) * sp.pi / 4
    assert sp.simplify(kc["B_3 per pair"] - 8 * sp.sqrt(2) * sp.pi * e3.ZS**2 * e3.PSI0**2) == 0
    assert sp.simplify(kc["B_3 of a hydrogen-like 1s state"] - 8 * sp.sqrt(2) * e3.ZS**5) == 0
    import hydrogen_el
    assert sp.simplify(hydrogen_el.constants(2)[3]["B"] - kc["B_3 of a hydrogen-like 1s state"].subs(e3.ZS, 2)) == 0
    # the two parts: 3 c(S, S) = 64 sqrt(2) pi and -2 c(u, v) = 16 sqrt(2) pi (per Z^2 psi0^2), four fifths and one fifth
    unit = sp.sqrt(2) * sp.pi * e3.ZS**2 * e3.PSI0**2
    assert sp.simplify(kc["c(S, S)"] - 64 * unit / 3) == 0 and sp.simplify(kc["c(u, v)"] + 8 * unit) == 0


def test_one_electron_analog():
    """A numerical test of the recipe for two sources of degree -1: hydrogen-like 2p, w = -(grad V) psi on both
    sides; the response's term in k^(-3/2) against the predicted 2 sqrt(2) pi Z^2 (free fit on k = 1e5, 1e6, 1e7)."""
    pred = e3.analog_prediction()
    assert sp.simplify(pred - 2 * sp.sqrt(2) * sp.pi * e3.ZS**2) == 0
    closure, ys = e3.one_electron_analog(ks=(1e5, 1e6, 1e7), Z=1.0, state="2p")
    assert abs(closure - 4 * math.pi / 3) < 1e-12
    fit = e3.tf.free_fit((1e5, 1e6, 1e7), ys)[0]
    assert abs(fit / float(pred.subs(e3.ZS, 1)) - 1) < 2e-5
    # two electrons (m = 1) have sqrt(2) times the one-electron factor: c(w, w) = 4 pi |a|^2, and c(U, w), c(s, s)
    # above are its contractions with b
    assert sp.simplify(sp.pi / 2 - sp.sqrt(2) * sp.sqrt(2) * sp.pi / 4) == 0
    rec = json.loads((ROOT / "helium/w3/el3_tail_analog.json").read_text())
    assert rec["ok"] is True and len(rec["states"]) == 3
    for row in rec["states"].values():
        assert abs(row["fits"][-1] / row["predicted"] - 1) < 2e-5 and row["grid"] < 1e-6
        assert all(a < b < row["predicted"] for a, b in zip(row["y"], row["y"][1:]))


def test_radial_moment_of_a_small_state():
    """Q_6T by the radial sum equals the state's own Q6T(); Q_6T(b^2) and B_ee at Omega = 6 are pinned."""
    row = e3.radial_moments("2^3S", (6,))[0]
    assert row["N"] == 118
    assert abs(row["Q6T"] - row["Q6T by the state's own method"]) < 1e-14
    assert abs(row["Q6T"] - 0.028112879) < 5e-9
    assert abs(row["Q6T(b^2)"] - 0.026549587) < 5e-9
    assert abs(float(e3.s_state_factor()) * row["Q6T(b^2)"] - 0.007079890) < 5e-9


def test_stored_records():
    rec = json.loads((ROOT / "helium/w3/el3_tail_form.json").read_text())
    assert rec["all checks pass"] is True and rec["S state: B_ee / Q_6T(b^2)"] == "4/15"
    assert "not tested on rows" in rec["status"]
    assert all(rec["known case"]["checks"].values()) and len(rec["known case"]["checks"]) == 4
    assert rec["known case"]["B_3 of a hydrogen-like 1s state"] == "8*sqrt(2)*Z**5"
    assert all(rec["checks"].values()) and len(rec["checks"]) == 12
    num = json.loads((ROOT / "helium/w3/el3_tail_number.json").read_text())
    assert num["same Q6T"] is True and abs(num["factor"] - 4 / 15) < 1e-15
    assert [r["omega"] for r in num["rows"]] == [8, 10, 12]
    last, prev = num["rows"][-1], num["rows"][-2]
    assert abs(num["B_ee"] - num["factor"] * last["Q6T(b^2)"]) < 1e-15
    assert abs(num["u"] - 2 * num["factor"] * abs(last["Q6T(b^2)"] - prev["Q6T(b^2)"])) < 1e-15
    # the same state's Q_6T at Omega = 12 against H3's exact value at Omega = 18 (its own table): 6 digits
    h3 = json.loads((ROOT / "helium/checks/h3/results_23S.json").read_text())["runs"]
    top = max(h3, key=lambda r: r["omega"])
    q6t = float(str(top["exact"]["Q6T"]).split()[0].strip("[]").split("+/-")[0])
    assert abs(last["Q6T"] - q6t) < 2e-7
    assert 0.0070 < num["B_ee"] < 0.0071 and num["u"] < 1e-5
