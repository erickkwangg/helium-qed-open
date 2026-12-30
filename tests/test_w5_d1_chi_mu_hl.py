"""Tests of W5 stage D1 part 2, step 3d part 2b (helium/w5/d1_chi_mu_hl.py; NOTES 52).

The committed values as produced; the soft F1 recomputed by a second route (the leading-power eikonal vertex with one
Feynman parameter, calibrated only by step 3a's committed ln_mu coefficient of F1(0)); the Dirac tree and the spinor
factor with explicit numeric Dirac matrices at random momenta; the two-Coulomb local parts and the final sum
reimplemented from scratch in SymPy, with no code shared with the script; the controls; a rerun that reproduces both
files (slow, about 20 s).
"""

import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
OUT = json.loads((W5 / "d1_chi_mu_hl.json").read_text())
RES = OUT["results"]
eps = sp.Symbol("epsilon")
LOC = {"epsilon": eps}


def _s(v):
    return sp.sympify(v, locals=LOC)


def test_committed_values_as_produced():
    assert OUT["all_checks_pass"] is True
    assert all(OUT["checks"].values()) and len(OUT["checks"]) == 8
    soft = RES["soft_per_Mm"]
    assert sp.cancel(_s(soft["F1_Q^1"]) - 1 / (6 * eps)) == 0
    assert sp.cancel(_s(soft["F1_Q^2"]) - 1 / (40 * eps)) == 0
    assert sp.cancel(_s(soft["F1_Q^0_unrenormalized"]) + 1 / (2 * eps)) == 0
    assert all(soft[f"F2_Q^{k}"] == "0" for k in range(3))
    assert RES["soft_F1_Q^1_over_dipole_unit"] == "1/2"
    assert RES["spinor_factor_S_through_lam2"] == "1 - Qv/8"
    assert RES["nr_on_shell_vertex_per_Mm"] == RES["qed_soft_vertex_times_S_per_Mm"]
    assert sp.cancel(_s(RES["nr_on_shell_vertex_per_Mm"]["Qv^2"]) - sp.Rational(11, 240) / eps) == 0
    assert RES["tree_local_part_q2_convention"] == "-1/2"
    k = RES["kernels_per_dipole_unit"]
    assert k["a_dj"] == {"s12": "-1", "Q4": "1/2", "E": "0"}
    assert k["b_Darwin_in_commutator"] == {"s12": "0", "Q4": "0", "E": "0"}
    assert k["c_G_FW"] == {"s12": "0", "Q4": "-1/4", "E": "0"}
    assert k["c_V_FW_Darwin"] == {"s12": "0", "Q4": "0", "E": "0"}
    assert RES["rest_in_units_of_S"] == {"s12": "-2", "Q4": "1", "E": "0"}
    for key in ("s12", "Q4", "E"):
        assert sp.cancel(_s(RES["rest_per_Mm"][key]) - _s(RES["left_part2a_per_Mm"][key])) == 0
    tot = RES["wordA_plus_F4_plus_rest_per_Mm"]
    assert sp.cancel(_s(tot["s12"]) - _s(RES["soft_region_run41_per_Mm"])) == 0
    assert tot["Q4"] == "0" and tot["E"] == "0"
    # part 2a's committed target is what this step had to give
    w4 = json.loads((W5 / "d1_chi_mu_words4.json").read_text())["results"]
    assert w4["left_for_H_L_and_subtraction_mirror_per_Mm"] == RES["left_part2a_per_Mm"]
    tb = RES["tree_breit_pauli_vs_dirac"]
    assert tb["breit_pauli_local_part_degree0"] == "-1/2" and tb["that_difference_free_of_u_Q1_Q2"] is True


def test_soft_F1_by_the_eikonal_route():
    """Leading power of the soft region (k ~ mu): between on-shell spinors gamma^mu (p'slash + 1) gamma_0 (pslash + 1)
    gamma_mu -> 4 p.p' gamma_0 in any dimension (no Pauli structure, so F2_soft = 0), times two eikonal propagators
    1/(-2 p'.k) 1/(-2 p.k). One Feynman parameter gives -2 k.P_x, P_x = x p + (1 - x) p', P_x^2 = 1 - x(1 - x) q^2,
    and the k integral scales as 1/P_x^2 times its value at q = 0. So F1_soft(q^2) = F1_soft(0) (1 - q^2/2)
    Int_0^1 dx/(1 - x(1 - x) q^2), exactly in eps. F1_soft(0) = C I(1, 2), I(1, 2) = Gamma(eps)/(2 Gamma(1 + eps)) per
    Mm; C from step 3a's committed ln_mu coefficient of F1(0) (Mm = 1 - 2 eps ln_mu + ...)."""
    Q, X = sp.symbols("Q X")
    ratio = sp.expand(sp.integrate(sp.series((1 - Q / 2) / (1 - X * (1 - X) * Q), Q, 0, 3).removeO(), (X, 0, 1)))
    assert ratio.coeff(Q, 0) == 1
    assert ratio.coeff(Q, 1) == sp.Rational(-1, 3) and ratio.coeff(Q, 2) == sp.Rational(-1, 20)
    I12 = sp.gammasimp(sp.gamma(eps) / (2 * sp.gamma(1 + eps)))
    ln_mu = sp.Symbol("ln_mu")
    eng = json.loads((W5 / "d1_chi_mu_engine.json").read_text())
    F10 = sp.sympify(eng["F1_mu_through_eps0"]["Q^0"], locals={"epsilon": eps, "ln_mu": ln_mu})
    # C I12 Mm at eps^0 carries ln_mu with coefficient -2 eps C/(2 eps) = -C
    C = -sp.expand(F10).coeff(ln_mu)
    soft0 = sp.cancel(C * I12)
    assert sp.cancel(soft0 - _s(RES["soft_per_Mm"]["F1_Q^0_unrenormalized"])) == 0
    # q^2 is Lorentz (Q = q^2): F1_soft = soft0 (1 - Q/3 - Q^2/20)
    assert sp.cancel(_s(RES["soft_per_Mm"]["F1_Q^1"]) - soft0 * ratio.coeff(Q, 1)) == 0
    assert sp.cancel(_s(RES["soft_per_Mm"]["F1_Q^2"]) - soft0 * ratio.coeff(Q, 2)) == 0


def _dirac():
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    I2, Z = np.eye(2), np.zeros((2, 2))
    g0 = np.block([[I2, Z], [Z, -I2]]).astype(complex)
    gs = [np.block([[Z, si], [-si, Z]]) for si in s]
    return g0, gs


def test_tree_and_spinor_factor_with_numeric_dirac_matrices():
    g0, gs = _dirac()
    rng = np.random.default_rng(20261230)
    one = np.eye(4)
    for _ in range(6):
        a, b, c = rng.normal(size=(3, 3)) * 0.4
        Er = np.sqrt(1 + a @ a)

        def sl(v):
            return Er * g0 - sum(vi * gi for vi, gi in zip(v, gs))

        T = np.trace((sl(a) + one) @ g0 @ (sl(b) + one) @ g0 @ (sl(c) + one)) / 8
        E = (a @ a) / 2
        assert abs(T.imag) < 1e-12
        assert abs(T.real - (2 + 3 * E + (a @ b + b @ c - a @ c) / 2)) < 1e-12
        # the tree's denominator p2^2 - 1 with p2^0 = Er
        assert abs((Er**2 - b @ b - 1) - (2 * E - b @ b)) < 1e-12
    # the spinor factor: u_s(p) from the positive-energy projector of H_D = alpha.p + beta acting on (xi_s, 0)
    alpha = [g0 @ g for g in gs]
    for _ in range(4):
        n1, n2 = rng.normal(size=(2, 3))
        n1, n2 = n1 / np.linalg.norm(n1), n2 / np.linalg.norm(n2)
        lam = 1e-3
        p, pp = lam * n1, lam * n2
        vals = []
        for mom in (p, pp):
            H = sum(m * al for m, al in zip(mom, alpha)) + g0
            En = np.sqrt(1 + mom @ mom)
            P = (H + En * one) / (2 * En)
            us = []
            for xi in (np.array([1, 0, 0, 0], complex), np.array([0, 1, 0, 0], complex)):
                w = P @ xi
                us.append(w / np.linalg.norm(w))
            vals.append(us)
        S = 0.5 * sum(np.vdot(vals[1][s_], vals[0][s_]) for s_ in range(2))
        Qv = (pp - p) @ (pp - p)
        assert abs(S.real - 1 + Qv / 8) < 1e-10 and abs(S.imag) < 1e-12


def test_local_parts_reimplemented():
    """From scratch: invariants E (p1^2 = p3^2 = 2E), u = p2^2, z = p1.p3, Q1 = (p1 - p2)^2, Q2 = (p2 - p3)^2;
    kernel N G0, G0 = 1/(E - u/2); local L = (N - N at u = 2E)/(E - u/2), symmetrized under Q1 <-> Q2,
    u -> 2z + Q1 + Q2 - u; s12 = z + (Q1 + Q2)/2 - 2E, Q4 = -(Q1 + Q2)."""
    E, u, z, Q1, Q2 = sp.symbols("E u z Q1 Q2")
    p12, p23 = (2 * E + u - Q1) / 2, (2 * E + u - Q2) / 2
    s12 = z + (Q1 + Q2) / 2 - 2 * E
    Q4 = -(Q1 + Q2)

    def local(N):
        N0 = N.subs(u, 2 * E)
        L = sp.cancel((N - N0) / (E - u / 2))
        assert not (sp.denom(L).free_symbols & {u, E, z, Q1, Q2})   # a polynomial in the invariants
        return sp.expand((L + L.subs({Q1: Q2, Q2: Q1, u: 2 * z + Q1 + Q2 - u}, simultaneous=True)) / 2)

    # dj = -(1/2) p^2 p: vertex -(p' - p).(dj(p') - dj(p)) = (1/2)(p'^4 - p^2 p'.p - p'^2 p'.p + p^4)
    def Odj(aa, bb, ab):
        return sp.Rational(1, 2) * (aa * aa - bb * ab - aa * ab + bb * bb)

    La = local(sp.expand(Odj(2 * E, u, p12) + Odj(u, 2 * E, p23)))
    assert sp.expand(La - (-1 * s12 + sp.Rational(1, 2) * Q4)) == 0
    # the Breit-Pauli propagator: G_FW/G0 - 1 at first order in -p^4/8, times the dipole vertex -(1/2) q^2
    b = sp.Symbol("b")
    Tk = lambda t: t / 2 - b * t**2 / 8  # noqa: E731
    c1 = sp.cancel(sp.diff((E - u / 2) / (Tk(2 * E) - Tk(u)), b).subs(b, 0))
    Lc = local(sp.expand((-Q1 / 2 - Q2 / 2) * c1))
    assert sp.expand(Lc - (-sp.Rational(1, 4) * Q4)) == 0
    # the Darwin term in the commutator and in V_FW: functions of Q1, Q2 only
    assert local(sp.expand(Q1**2 / 16 + Q2**2 / 16)) == 0
    assert local(sp.expand(Q1 * Q2 / 8)) == 0
    # the mirror: (F1(q1^2) - 1)_soft T0 + (1 <-> 2), T0 = (N_tree/2) G0, q^2 = -Q (Lorentz)
    f1, f2 = _s(RES["soft_per_Mm"]["F1_Q^1"]), _s(RES["soft_per_Mm"]["F1_Q^2"])
    Ntree = 2 + 3 * E + (p12 + p23 - z) / 2
    Nm = sp.expand((f1 * (-Q1) + f2 * Q1**2 + f1 * (-Q2) + f2 * Q2**2) * Ntree / 2)
    Lm = local(Nm)
    lam_ = sp.Symbol("lam_")
    Lm2 = sp.expand(sp.expand(Lm.subs({v: lam_**2 * v for v in (E, u, z, Q1, Q2)}, simultaneous=True)).coeff(lam_, 2))
    dip = sp.Rational(1, 3) / eps
    rest = sp.expand(dip * (La + Lc) - Lm2)
    left = RES["left_part2a_per_Mm"]
    target = _s(left["s12"]) * s12 + _s(left["Q4"]) * Q4 + _s(left["E"]) * E
    assert sp.cancel(rest - target) == 0
    # without the mirror, or with dj's sign flipped, the target is missed
    assert sp.cancel(dip * (La + Lc) - target) != 0
    assert sp.cancel(dip * (-La + Lc) - Lm2 - target) != 0


def test_controls_fail():
    ctl = RES["negative_controls"]
    for k in ("dj_wrong_sign", "mirror_left_out", "G_FW_correction_left_out"):
        assert ctl[k]["equals_left"] is False
    assert ctl["S_without_Darwin_term_matches"] is False
    assert ctl["vertex_without_four_p_words_matches"] is False
    assert ctl["vertex_without_four_p_words_E_dependence"] == "Qv/(3*epsilon)"


@pytest.mark.slow
def test_rerun_reproduces_files(tmp_path):
    code = ("import sys, pathlib; sys.path.insert(0, %r); import d1_chi_mu_hl as m; m.main(outdir=pathlib.Path(%r))"
            % (str(W5), str(tmp_path)))
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True, timeout=600)
    new = json.loads((tmp_path / "d1_chi_mu_hl.json").read_text())
    old = dict(OUT)
    new.pop("seconds")
    old.pop("seconds")
    assert new == old
    strip = lambda t: [ln for ln in t.splitlines() if not ln.startswith("all checks pass")]  # noqa: E731
    assert strip((tmp_path / "d1_chi_mu_hl_output.txt").read_text()) == strip(
        (W5 / "d1_chi_mu_hl_output.txt").read_text())
