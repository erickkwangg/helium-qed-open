"""W3 run 29 (step 6, exploratory): tests of helium/w3/el2_split.py, the two-electron (K) part of E_L2 of 2^3S
apart and its split by the energy of the intermediate states. No number here is tested against a published one
(none exists for the K part); the stored rows are tested against the state's own direct values."""
import json
import math
import pathlib
import sys

import mpmath as mp
import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_split as sp6  # noqa: E402


def made_up_row(seed=3, n=40):
    rng = np.random.default_rng(seed)
    om = np.sort(10 ** rng.uniform(-1.3, 7, n))
    return {"omegas": list(om), "alpha": list(rng.normal(size=n)), "alpha_K": list(rng.normal(size=n) / (1 + om)),
            "beta": list(rng.normal(size=n) / (1 + om) ** 0.5), "s": 0.37}


def test_gradient_of_the_potential_sympy():
    """D_K2's formula uses [H, d] = -(d V), d V = Z r_1/r_1^3 + Z r_2/r_2^3 for d = d_1 + d_2: the 1/r_12 term drops."""
    x1, y1, z1, x2, y2, z2, Z = sp.symbols("x1 y1 z1 x2 y2 z2 Z", real=True)
    c1, c2 = (x1, y1, z1), (x2, y2, z2)
    r1, r2 = sp.sqrt(sum(u**2 for u in c1)), sp.sqrt(sum(u**2 for u in c2))
    r = sp.sqrt(sum((u - v)**2 for u, v in zip(c1, c2)))
    V = -Z / r1 - Z / r2 + 1 / r
    for i in range(3):
        assert sp.simplify(sp.diff(V, c1[i]) + sp.diff(V, c2[i]) - Z * c1[i] / r1**3 - Z * c2[i] / r2**3) == 0


def test_angular_average_of_K_sympy():
    """The frozen-core formula uses the average of K^ij = (delta^ij + n^i n^j)/r over the directions n: (4/3) delta^ij/r."""
    th, ph = sp.symbols("theta phi", real=True)
    n = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))
    for i in range(3):
        for j in range(3):
            avg = sp.integrate(sp.integrate(((1 if i == j else 0) + n[i] * n[j]) * sp.sin(th), (th, 0, sp.pi)),
                               (ph, 0, 2 * sp.pi)) / (4 * sp.pi)
            assert sp.simplify(avg - (sp.Rational(4, 3) if i == j else 0)) == 0


def test_pure_sum_is_the_finite_part_of_the_k_integral():
    """E_K = (4/3 pi) lim [int_0^K k P_K dk - A_K,N K - D_K,N ln K], with the integral in closed form per pseudostate,
    against k_sums' pure sum; 40 digits, K = 1e40."""
    row = made_up_row()
    s = sp6.k_sums(row)
    mp.mp.dps = 60
    K = mp.mpf(10) ** 40
    tot, A, D = mp.mpf(0), mp.mpf(0), mp.mpf(0)          # A and D in 60 digits too: they multiply K
    for om, ak, be in zip(row["omegas"], row["alpha_K"], row["beta"]):
        t = -3 * mp.mpf(ak) * mp.mpf(be) / mp.mpf(row["s"])
        tot += t * (K - mp.mpf(om) * mp.log1p(K / mp.mpf(om)))
        A += t
        D -= t * mp.mpf(om)
    assert abs(float(A) - s["A_K_N"]) <= 1e-12 * abs(s["A_K_N"]) and abs(float(D) - s["D_K_N"]) <= 1e-12 * abs(s["D_K_N"])
    fin = tot - A * K - D * mp.log(K)
    assert abs(float(sp6.C2 * fin) - s["pure"]) <= 1e-9 * max(1.0, abs(s["pure"]))
    # the integrand itself: k P_K -> A_K,N + D_K,N/k
    # (in doubles: at k = 1e11 the next term is 1e-4 of D/k and the rounding of A is 3e-4 of it)
    k = 1e11
    assert abs(sp6.kp_k(row, [k])[0] - s["A_K_N"] - s["D_K_N"] / k) <= 2e-3 * abs(s["D_K_N"] / k)


def test_split_is_additive_and_linear():
    row = made_up_row(5)
    s = sp6.k_sums(row)
    assert abs(sp6.above(row, 0.0) - s["pure"]) <= 1e-12 * abs(s["pure"])
    lo = sp6.above(row, 0.0) - sp6.above(row, 40.0)
    om, ak, be = (np.array(row[k]) for k in ("omegas", "alpha_K", "beta"))
    m = om < 40.0
    assert abs(lo + sp6.C2 * 3 * np.sum(ak[m] * be[m] * om[m] * np.log(om[m])) / row["s"]) <= 1e-12
    # K part + one-electron part = the whole source
    whole = -sp6.C2 * 3 * np.sum(np.array(row["alpha"]) * be * om * np.log(om)) / row["s"]
    assert abs(sp6.above(row, 0.0, part="K") + sp6.above(row, 0.0, part="1e") - whole) <= 1e-12 * abs(whole)


def test_frozen_core_formula_is_the_sum_with_the_cores_weights():
    """If the K part's weights are those of a core's dipole spectrum, t_n = -(2/3) <1/r_o> w_n (the angular average
    above), the pure sum is (8 Z/(9 pi)) Q_3 [mean of ln omega], with Q_3 = (1/2) <4 pi delta>_core <1/r_o> and
    sum w omega = (Z/2) <4 pi delta>_core: RV1's formula, where the mean is ln(Z^2 k_0/2) for a 1s core."""
    rng = np.random.default_rng(11)
    om = 10 ** rng.uniform(-0.5, 6, 30)
    w = rng.uniform(0.1, 1, 30) / om**1.5
    x, Zc, s = 0.413, 2, 0.29                       # <1/r_o>, the charge, the norm
    t = -(2 / 3) * x * w                            # = 3 alpha_K beta / s
    row = {"omegas": list(om), "alpha_K": list(t * s / 3), "beta": [1.0] * 30, "alpha": [0.0] * 30, "s": s}
    D = float(np.sum(w * om))
    q3 = 0.5 * (2 * D / Zc) * x
    mean = float(np.sum(w * om * np.log(om)) / D)
    assert abs(sp6.k_sums(row)["pure"] - 8 * Zc / (9 * math.pi) * q3 * mean) <= 1e-12


def test_K_is_transverse_sympy():
    """d_j K^ij = 0 away from r = 0. Hence <(K d_2 psi).(r_1/r_1^3) psi> = -(1/2) <psi^2 (r_1/r_1^3)_i d_2j K^ij> = 0:
    the nuclear part of the K part's 'direct' strength vanishes, and D_K2 is the nuclear part of the 'cross' one."""
    x, y, z = c = sp.symbols("x y z", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    for i in range(3):
        div = sum(sp.diff((1 if i == j else 0) / r + c[i] * c[j] / r**3, c[j]) for j in range(3))
        assert sp.simplify(div) == 0


def test_one_electron_current_nuclear_identity_sympy():
    """(lap psi)(F . grad psi) is a total divergence for a constant vector F: d_i [d_i psi F_j d_j psi - (1/2) F_i |grad psi|^2].
    With F = Z r_2/r_2^3 (constant in r_1) the nuclear part of the one-electron current's cross strength vanishes."""
    x, y, z = c = sp.symbols("x y z", real=True)
    F = sp.symbols("F1 F2 F3", real=True)
    f = sp.Function("f")(x, y, z)
    g = [sp.diff(f, u) for u in c]
    lhs = sum(sp.diff(f, u, 2) for u in c) * sum(Fj * gj for Fj, gj in zip(F, g))
    flux = [g[i] * sum(Fj * gj for Fj, gj in zip(F, g)) - sp.Rational(1, 2) * F[i] * sum(gj**2 for gj in g) for i in range(3)]
    assert sp.simplify(sp.expand(lhs - sum(sp.diff(flux[i], c[i]) for i in range(3)))) == 0


def test_integration_by_parts_step_sympy():
    """The step behind P3_D_cross: (grad L).F psi = div(L F psi) - L (div F) psi - L F.grad psi for any L, psi and
    vector field F; and div_1 of r/r^3 (the electron-electron part of grad_2 V) vanishes away from r = 0, so only
    4 pi delta^3(r) is left, which a triplet state does not see (zero_check tests that on the quadrature)."""
    x, y, z = c = sp.symbols("x y z", real=True)
    Lf, psi = sp.Function("L")(x, y, z), sp.Function("psi")(x, y, z)
    F = [sp.Function(f"F{i}")(x, y, z) for i in range(3)]
    lhs = sum(sp.diff(Lf, c[i]) * F[i] * psi for i in range(3))
    rhs = (sum(sp.diff(Lf * F[i] * psi, c[i]) for i in range(3)) - Lf * psi * sum(sp.diff(F[i], c[i]) for i in range(3))
           - Lf * sum(F[i] * sp.diff(psi, c[i]) for i in range(3)))
    assert sp.simplify(sp.expand(lhs - rhs)) == 0
    r = sp.sqrt(x**2 + y**2 + z**2)
    assert sp.simplify(sum(sp.diff(c[i] / r**3, c[i]) for i in range(3))) == 0


def test_antisymmetric_states_cannot_tell_the_labels_apart_sympy():
    """NOTES 37a, claim P-167 (e): for an antisymmetric psi, <Phi|d_1 psi> = <Phi|d_2 psi> on any antisymmetric Phi
    and <Phi|d_1 psi> = -<Phi|d_2 psi> on any symmetric Phi (relabel the electrons). So rows whose intermediate
    states are antisymmetric weight 'the same electron' and 'the other electron' alike, and the label-resolved
    cross part needs the symmetric sector. Exact, on a model with one coordinate per electron and functions with
    no other symmetry; both projections are checked to be non-zero."""
    x1, x2 = sp.symbols("x1 x2", real=True)

    def swap(f):
        return f.subs({x1: x2, x2: x1}, simultaneous=True)

    def integral(f):
        return sp.integrate(sp.integrate(sp.expand(f), (x1, -sp.oo, sp.oo)), (x2, -sp.oo, sp.oo))

    g = sp.exp(-(x1**2 + 2 * x2**2)) * (1 + x1)
    h = sp.exp(-(3 * x1**2 + x2**2) / 2) * (x1 + 2 * x2**2 + x1 * x2)
    psi, phi_a, phi_s = g - swap(g), h - swap(h), h + swap(h)
    a1, a2 = integral(phi_a * sp.diff(psi, x1)), integral(phi_a * sp.diff(psi, x2))
    s1, s2 = integral(phi_s * sp.diff(psi, x1)), integral(phi_s * sp.diff(psi, x2))
    assert sp.simplify(a1 - a2) == 0 and abs(float(a1)) > 0.1
    assert sp.simplify(s1 + s2) == 0 and abs(float(s1)) > 0.1


def test_label_strengths_on_a_small_state():
    """From scratch (state Omega = 4, order 6; a few seconds): the two labels add up to the unlabelled values, and the
    nuclear part of the cross strength alone is D_K2 (the identity above, here to the quadrature's accuracy)."""
    from states import solve_state
    st = solve_state("2^3S", 4)
    lab, d = sp6.label_row(st, 6), sp6.direct_row(st, 6)
    assert abs(lab["A_cross"] + lab["A_direct"] - d["A_K"]) <= 1e-12
    assert abs(lab["D_cross"] + lab["D_direct"] - d["D_K2"]) <= 1e-12
    assert abs(lab["D_cross_nuclear"] - d["D_K2"]) <= 1e-6
    assert abs(lab["D_direct"]) < 0.01 * abs(d["D_K2"]) and abs(lab["A_direct"]) < 0.01 * d["A_K"]
    # the one-electron current's cross strength: its nuclear part and the zero check vanish (identities), to the
    # accuracy of order 6 on the 1/r^2 singularities
    assert abs(lab["P3_D_cross_nuclear"]) <= 1e-5 and abs(lab["zero_check"]) <= 1e-5
    assert 0 < lab["P3_D_cross"] < 0.01 * abs(d["D_K2"])


# ---------------------------------------------------------------------------------------------------------
# the stored rows and the stored outcome

def _stored():
    f = W3 / "el2_split_23S.json"
    if not f.exists():
        pytest.skip("el2_split_23S.json is not built")
    return json.loads(f.read_text())


def test_rebuilt_rows_are_el2_pl2s_rows():
    """`build` is el2_pl2.build with one more projection: the rebuilt rows give the stored rows' sums back.
    The closure and sum w to rounding. The Thomas-Reiche-Kuhn sum and the lowest omega only to the accuracy of a
    double-precision spectrum whose largest eigenvalue is 1e9 (what check 3 measures, 1e-8): two builds of the
    Omega_S = 10 rows differ by 6e-8 and 3e-9 there, the Omega_S = 8 row not at all."""
    pairs = ["S10_P6_low_r12", "S8_P6_low_r12", "S10_P7_low_r12"]
    seen = 0
    for name in pairs:
        new, old = W3 / "el2_split_rows" / f"{name}.json", W3 / "el2_pl2_rows" / f"{name}.json"
        if not (new.exists() and old.exists()):
            continue
        a, b = json.loads(new.read_text()), json.loads(old.read_text())
        assert a["N_P"] == b["N_P"] and a["ladder"] == b["ladder"]
        for key, tol in (("closure", 1e-10), ("sum_w", 1e-12), ("trk", 2e-7)):
            assert abs(a[key] / b[key] - 1) <= tol, (name, key)
        assert abs(a["omegas"][0] - b["omegas"][0]) <= 2e-8
        seen += 1
    if not seen:
        pytest.skip("no rebuilt row has a stored partner")


def test_stored_rows_pass_their_guards():
    out = _stored()
    for key, r in out["rows"].items():
        assert r["guards_pass"], key
        assert r["check1"] <= 1e-9 and r["check2"] <= 1e-7 and r["check3"] <= 1e-7
        assert abs(r["A_K_rel"]) <= 1e-3 and abs(r["D_K_rel"]) <= 2e-2
    for r in out["direct"]:
        assert abs(r["norm_rel"]) <= 1e-8
    # rule A2's rows hold the same A_K = K/2 on the same state and order
    a2 = {(r["omega"], r["order"]): r["K"] for r in json.loads((W3 / "el2_a2_23S.json").read_text())["rows"]}
    for r in out["direct"]:
        assert abs(r["A_K"] - 0.5 * a2[(r["omega"], r["order"])]) <= 1e-12


def test_stored_outcome():
    """Pins of the stored outcome (exploratory estimates; see the file's own text for what they mean)."""
    out = _stored()
    v = out["value"]
    assert abs(sum(v["terms"].values()) - v["u"]) <= 1e-12
    assert abs(out["rows"]["W10"]["est"] - v["E_L2_K"]) <= 1e-12
    assert abs(v["E_L2_K"] - 9.6227) <= 1e-4 and abs(v["u"] - 0.0159) <= 1e-4
    assert abs(v["frozen_core_formula"] - 9.6736) <= 1e-4 and abs(v["non_contact_E_L"] - 9.8384) <= 1e-4
    # the addendum: the non-contact coefficient of the logarithm by part (stored constants)
    ncl = v["non_contact_log"]
    assert abs(ncl["E_L1"] + ncl["E_L2"] + ncl["E_L3"] - ncl["sum"]) <= 1e-12
    for key, pin in (("E_L1", 0.6054), ("E_L2", -2.9885), ("E_L3", -0.2956), ("K", -2.6231), ("sum", -2.6787),
                     ("frozen_K", -2.6306), ("model", -2.8937)):
        assert abs(ncl[key] - pin) <= 1e-4, key
    # RV5's model total times 10/11 is the formula's number (the two printed coefficients, 44/45 pi and 40/45 pi)
    assert abs(out["model_total"] * 10 / 11 - v["frozen_core_formula"]) <= 2e-4
    # the label-resolved strengths: both labels add up; the cross share of the strength is 1.0043
    dk = {(r["omega"], r["order"]): r for r in out["direct"]}
    a2 = {(r["omega"], r["order"]): r["cross"] for r in json.loads((W3 / "el2_a2_23S.json").read_text())["rows"]}
    for r in out["labels"]:
        d = dk[(r["omega"], r["order"])]
        assert abs(r["A_cross"] + r["A_direct"] - d["A_K"]) <= 1e-12 and abs(r["D_cross"] + r["D_direct"] - d["D_K2"]) <= 1e-12
        assert abs(r["D_cross_nuclear"] - d["D_K2"]) <= 1e-8
        assert abs(r["D_cross"] / d["D_K2"] - 1.004298) <= 2e-6
        # the one-electron current: rule A2's rows hold the same A (their 'cross'/2); the two identities; the size
        assert abs(r["P3_A_cross"] - 0.5 * a2[(r["omega"], r["order"])]) <= 1e-12
        assert abs(r["P3_D_cross_nuclear"]) <= 1e-7 and abs(r["zero_check"]) <= 1e-7
        assert abs(r["P3_D_cross"] / d["D_K2"] + 0.0028) <= 2e-4
    # every row's partial sums at RV5's three thresholds lie within 0.45 of the model's numbers times 10/11
    for cz in ("10", "50", "172"):
        e = out["split"][cz]
        assert max(abs(x - e["model_above_times_10_11"]) for x in e["rows"].values()) <= 0.45
    assert abs(v["frozen_core_formula"] - 8 * 2 / (9 * math.pi) * v["Q3"] * (v["lnk0_own"] + math.log(2))) <= 1e-12
    # the split's partial sums fall with the threshold and start at the value
    sp_ = out["split"]
    vals = [sp_[k]["rows"]["W10"] for k in ("0", "10", "50", "172", "1000", "10000")]
    assert abs(vals[0] - v["E_L2_K"]) <= 1e-9
    text = (W3 / "el2_split_23S.txt").read_text()
    assert f"{v['E_L2_K']:.4f}" in text and f"{v['u']:.4f}" in text
