"""Tests of W5 stage D1 part 2, step 3d part 2a (helium/w5/d1_chi_mu_words4.py; NOTES 51).

The committed values as produced; the four-p word classes recomputed in mpmath from their definitions (measure,
radial integrals by quadrature, hand contractions of the angular tensors), with no code shared with the script; the
two-Coulomb kernel split checked with explicit 3-vectors; the controls and the recorded target; a rerun that
reproduces both files (about 5 s).
"""

import json
import pathlib
import random
import subprocess
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
OUT = json.loads((W5 / "d1_chi_mu_words4.json").read_text())
RES = OUT["results"]
eps = sp.Symbol("epsilon")
CW3 = {"S1": sp.Rational(3, 5), "S2": sp.Rational(-1, 5), "W": sp.Rational(2, 5)}   # D4's c_W(3)


def test_committed_values_as_produced():
    assert OUT["all_checks_pass"] is True
    assert all(OUT["checks"].values()) and len(OUT["checks"]) == 6
    for w, c in CW3.items():
        r = RES["d_dim_classes_per_Mm"][w]
        assert sp.cancel(sp.sympify(r["sum"], locals={"epsilon": eps}) - c / (6 * eps)) == 0
        assert r["equals_cW(3)_units_of_S_exactly"] is True
    basis = {k: RES["kernels"][k]["basis_s12_Q4_E"] for k in ("S1", "S2", "W", "A_born_(gradV)^2")}
    assert basis["S1"] == {"s12": "1", "Q4": "-1", "E": "0"}
    assert basis["S2"] == {"s12": "2", "Q4": "0", "E": "0"}
    assert basis["W"] == {"s12": "2", "Q4": "-1", "E": "0"}
    assert basis["A_born_(gradV)^2"] == {"s12": "1", "Q4": "0", "E": "0"}
    assert RES["F4_four_p_words_per_Mm"] == {"s12": "1/(6*epsilon)", "Q4": "-1/(6*epsilon)", "E": "0"}
    assert RES["left_for_H_L_and_subtraction_mirror_per_Mm"] == {"s12": "-1/(3*epsilon)", "Q4": "1/(6*epsilon)",
                                                                  "E": "0"}
    assert RES["left_s12_in_units_of_S"] == "-2" and RES["left_s12_over_dipole_unit"] == "-1"
    assert RES["reading_left_s12_equals_c0_HL_units_of_S_exactly"] is True
    assert RES["soft_decomposition_check"]["equal"] is True


def _classes_mpmath(e):
    """The four-p classes per Mm at mu = 1 and eps = e, from definitions only."""
    e = mp.mpf(e)
    d = 3 - 2 * e
    omega_d = 2 * mp.pi ** (d / 2) / mp.gamma(d / 2)
    n_eps = 4 * mp.pi**2 * omega_d / (2 * (2 * mp.pi) ** d * (4 * mp.pi) ** e * mp.gamma(1 + e))
    # radial integrals, k = tan(theta): Int k^m/(1 + k^2)^(s/2) dk = Int sin^m cos^(s-2-m) dtheta on [0, pi/2]
    def rad(m, s):
        f1 = lambda th: mp.sin(th) ** m * mp.cos(th) ** (s - 2 - m)  # noqa: E731
        f2 = lambda ph: mp.cos(ph) ** m * mp.sin(ph) ** (s - 2 - m)  # noqa: E731
        return mp.quad(f1, [0, mp.pi / 4]) + mp.quad(f2, [0, mp.pi / 4])
    # T: measure k^(d-1)/omega, the word's two P's give k^2, three letters: (-1)^3/omega^4
    RT = rad(d - 1 + 2, 5)
    # LS: measure k^(d-1)/omega times mu^2/k^2, four P's give k^4, five letters: (-1)^5/omega^6
    RL = rad(d - 1 - 2 + 4, 7)
    den = d * (d + 2)
    # hand contractions: T projector with two P's, [(d + 1) dd - dd - dd]/(d (d + 2)):
    #   PXP -> (d S1 - S2)/den, XPP -> (d - 1) W2/den, PPX -> (d - 1) W1/den
    # LS, <khat^4> = (dd + dd + dd)/den: PPXPP -> (2 S1 + S2)/den, PXPPP -> 3 W2/den, PPPXP -> 3 W1/den
    # E = -Int (...) <(Y + omega)^-1>, word coefficient (-1)^n: overall + for odd n
    T = {"S1": d / den, "S2": -1 / den, "W": (d - 1) / den}
    L = {"S1": 2 / den, "S2": 1 / den, "W": 3 / den}
    return {w: n_eps * (RT * T[w] + RL * L[w]) for w in T}


def test_classes_in_mpmath_from_definitions():
    # 60 digits: the slow tails leave about (10^-dps)^0.4 relative at the endpoint (run 41's note in quad_radial);
    # at 30 digits this test reached only 1e-14
    with mp.workdps(60):
        for e in ("0.2", "0.37"):
            vals = _classes_mpmath(e)
            for w, c in CW3.items():
                target = c / (6 * mp.mpf(e))
                assert abs(vals[w] - target) < mp.mpf(10) ** -20 * abs(target), (w, e, vals[w], target)
                script = sp.sympify(RES["d_dim_classes_per_Mm"][w]["sum"], locals={"epsilon": eps})
                assert abs(vals[w] - mp.mpf(sp.N(script.subs(eps, sp.Rational(e)), 60))) < mp.mpf(10) ** -20


def _vec(rng):
    return [sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(3)]


def test_kernel_split_with_explicit_vectors():
    """K(p2) = N0(Q1, Q2, E) G0(p2) + L(p2), from the operator definitions in components, at random p2; and the
    symmetrized local part equals the committed (s12, Q4, E) combination."""
    Es, us, zs, Q1s, Q2s = sp.symbols("E u z Q1 Q2")
    rng = random.Random(7)
    p1 = [sp.Integer(1), sp.Integer(2), sp.Integer(2)]
    p3 = [sp.Integer(2), sp.Integer(-1), sp.Integer(2)]           # |p1|^2 = |p3|^2 = 9
    Ev = sp.Rational(9, 2)

    def dotv(a, b):
        return sum(ai * bi for ai, bi in zip(a, b))

    def A_B(word, P):
        """(list of A components, list of B components) over the word's index set."""
        if word == "S1":
            comps = [P[a] * P[b] for a in range(3) for b in range(3)]
            return comps, comps
        if word == "S2":
            return [dotv(P, P)], [dotv(P, P)]
        if word == "W":   # [p^2 p^a, [V, p^a]]
            return [dotv(P, P) * P[a] for a in range(3)], [P[a] for a in range(3)]
        raise ValueError(word)

    def O(word, Pp, P):
        Ap, Bp = A_B(word, Pp)
        A, B = A_B(word, P)
        val = -sum((ap - a) * (bp - b) for ap, a, bp, b in zip(Ap, A, Bp, B))
        return val / 2 if word in ("S1", "S2") else val

    for word in ("S1", "S2", "W"):
        k = RES["kernels"][word]
        N0 = sp.sympify(k["nonlocal_N0_q2_convention"], locals={"E": Es, "Q1": Q1s, "Q2": Q2s})
        Lq = sp.sympify(k["local_q2_convention"], locals={"E": Es, "u": us, "z": zs, "Q1": Q1s, "Q2": Q2s})
        bas = {kk: sp.Rational(v) for kk, v in k["basis_s12_Q4_E"].items()}
        for _ in range(4):
            p2 = _vec(rng)
            u2 = dotv(p2, p2)
            if u2 == 2 * Ev:
                continue
            G0 = 1 / (Ev - u2 / 2)
            K = (O(word, p1, p2) + O(word, p2, p3)) * G0
            q1 = [a - b for a, b in zip(p1, p2)]
            q2 = [a - b for a, b in zip(p2, p3)]
            sub = {Es: Ev, us: u2, zs: dotv(p1, p3), Q1s: dotv(q1, q1), Q2s: dotv(q2, q2)}
            assert sp.simplify(K - N0.subs(sub) * G0 - Lq.subs(sub)) == 0, word
            # symmetrized local part
            p2b = [a + c - b for a, b, c in zip(p1, p2, p3)]
            q1b = [a - b for a, b in zip(p1, p2b)]
            q2b = [a - b for a, b in zip(p2b, p3)]
            subb = {Es: Ev, us: dotv(p2b, p2b), zs: dotv(p1, p3), Q1s: dotv(q1b, q1b), Q2s: dotv(q2b, q2b)}
            Lsym = (Lq.subs(sub) + Lq.subs(subb)) / 2
            s12v = -dotv(q1, q2)
            Q4v = -(dotv(q1, q1) + dotv(q2, q2))
            assert sp.simplify(Lsym - (bas["s12"] * s12v + bas["Q4"] * Q4v + bas["E"] * Ev)) == 0, word


def test_controls_and_target():
    ctl = RES["negative_controls"]
    assert ctl["T_no_direction"]["matches_37b"] is False
    assert ctl["LS_pairwise"]["matches_37b"] is False
    assert ctl["direct_route_without_X0_term_matches"] is False
    assert ctl["x_convention_S1_s12_equals_D4_content"] is False
    assert ctl["x_convention_S1"] == {"E": "8", "Q4": "0", "s12": "2"}
    # the recorded target in units of S against R2's committed c0 of H_L1 + H_L2 in Z^2/r1^4
    blocks = json.loads((W5 / "d10_r2_chi_blocks.json").read_text())
    assert RES["c0_H_L1+H_L2_in_Z2/r1^4_units_of_S"] == blocks["c0"]["NN"]["H_L1+H_L2"] == "-2"
    # word A + F4 + left = run 41's soft region
    reg = json.loads((W5 / "d1_chi_mu_regions.json").read_text())["results"]["mu0"]
    soft = sp.sympify(reg["soft_component_chi_per_Mm"], locals={"epsilon": eps})
    A = sp.sympify(reg["word_A_d_dim_per_Mm"]["sum"], locals={"epsilon": eps})
    F4 = sp.sympify(RES["F4_four_p_words_per_Mm"]["s12"], locals={"epsilon": eps})
    left = sp.sympify(RES["left_for_H_L_and_subtraction_mirror_per_Mm"]["s12"], locals={"epsilon": eps})
    assert sp.cancel(A + F4 + left - soft) == 0


def test_rerun_reproduces_files(tmp_path):
    code = ("import sys, pathlib; sys.path.insert(0, %r); import d1_chi_mu_words4 as m; "
            "m.main(outdir=pathlib.Path(%r))" % (str(W5), str(tmp_path)))
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True, cwd=str(ROOT))
    new = json.loads((tmp_path / "d1_chi_mu_words4.json").read_text())
    new.pop("seconds")
    old = dict(OUT)
    old.pop("seconds")
    assert new == old
    strip = lambda s: [ln for ln in s.splitlines() if not ln.startswith("all checks pass")]  # noqa: E731
    assert strip((tmp_path / "d1_chi_mu_words4_output.txt").read_text()) == \
        strip((W5 / "d1_chi_mu_words4_output.txt").read_text())


def test_reading_velocity_correction_gives_the_rest():
    """NOTES 51g's reading, arithmetic only, from committed JSON: delta_j = -p^2 p/2 in both velocities turns
    <v.Xv> into -(1/2)<W1 + W2> at the dipole class (run 41: Mm/(3 eps) per unit <v.Xv>); with W's local part
    (s12, Q4, E) = (2, -1, 0) that equals what is left for H_L and the subtraction's mirror."""
    reg = json.loads((W5 / "d1_chi_mu_regions.json").read_text())["results"]["mu0"]
    dip = sp.sympify(reg["dipole_unit_d_dim_per_Mm"]["sum"], locals={"epsilon": eps})
    Wb = {k: sp.Rational(v) for k, v in RES["kernels"]["W"]["basis_s12_Q4_E"].items()}
    left = {k: sp.sympify(v, locals={"epsilon": eps}) for k, v in RES["left_for_H_L_and_subtraction_mirror_per_Mm"].items()}
    for k in ("s12", "Q4", "E"):
        assert sp.cancel(-sp.Rational(1, 2) * dip * Wb[k] - left[k]) == 0, k
    # a control: delta_j with the wrong factor (-p^2 p/4) misses
    assert sp.cancel(-sp.Rational(1, 4) * dip * Wb["s12"] - left["s12"]) != 0
