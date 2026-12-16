"""Task R3 (W2), run 17: the stored points of E_iv of the alpha^6 m^2/M correction of helium 2^3S
(helium/w2/recoil_e6_iv_rows/), the rule applied to them, and the stored value. Reads files only."""

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import recoil_e6_iv as riv  # noqa: E402

H, T = 0.01, 0.001


def _points():
    return riv.load_points(riv.ROW_DIR)


def _value(points, omega_s, name, omega_d, key="transformed"):
    return float(points[omega_s][name]["rows"][str(omega_d)][key])


def test_every_production_point_is_stored_with_the_rules_settings():
    points = _points()
    assert set(riv.PRODUCTION) == {10, 12}
    assert riv.PRODUCTION[12] == ((4, 6, 8), ("k0", "k1", "k-1"))
    assert riv.PRODUCTION[10] == ((4, 6), ("k0", "k1", "k-1", "k2", "k-2", "t1", "t-1"))
    sizes = {4: 153, 6: 370, 8: 730}
    for omega_s, (omega_ds, names) in riv.PRODUCTION.items():
        for name in names:
            p = points[omega_s][name]
            assert p["quadrature_n"] == 8 and p["rule"] == "log" and p["omega_D"] == list(omega_ds)
            kind, mult, t, kappa = riv.parse_point(name)
            assert p["t"] == str(t) and p["kappa"] == str(kappa)
            for od in omega_ds:
                assert p["rows"][str(od)]["N_D"] == sizes[od]
    assert points[10]["k0"]["N_S"] == 411 and points[12]["k0"]["N_S"] == 658


def test_kappa_zero_is_run7s_stored_row():
    """At t = kappa = 0 the new code must return run 7's transformed sum of the same bases (log rule,
    order 8), which is stored with twelve decimals."""
    points = _points()
    stored = {(r["omega_S"], r["omega_D"]): float(r["transformed"])
              for r in json.loads(riv.ED_STORE.read_text())["rows"] if r["quadrature_n"] == 8 and r["rule"] == "log"}
    for omega_s, (omega_ds, _) in riv.PRODUCTION.items():
        for od in omega_ds:
            assert abs(_value(points, omega_s, "k0", od) - stored[(omega_s, od)]) < 2e-12


def test_plain_sum_lies_above_the_transformed_one_and_both_fall_with_the_basis():
    points = _points()
    for omega_s, (omega_ds, names) in riv.PRODUCTION.items():
        for name in names:
            plain = [_value(points, omega_s, name, od, "plain") for od in omega_ds]
            smooth = [_value(points, omega_s, name, od, "smooth_second_order") for od in omega_ds]
            for od, pl in zip(omega_ds, plain):
                assert pl > _value(points, omega_s, name, od)
            assert plain == sorted(plain, reverse=True) and smooth == sorted(smooth, reverse=True)


def test_stretched_states_follow_the_exact_law():
    """A known answer: under H + t T, E_D(t) (1 + t)^5 = E_D(0). In the fixed bases of (10, 6) the
    transformed sum follows it to 1e-6 at t = +-1/1000, and the plain sum is at least five times worse."""
    points = _points()
    for od, bound in ((6, 1e-6), (4, 1e-5)):
        e0 = _value(points, 10, "k0", od)
        dev = {s: _value(points, 10, f"t{s}", od) / e0 * (1 + s * T) ** 5 - 1 for s in (1, -1)}
        assert max(abs(v) for v in dev.values()) < bound
        p0 = _value(points, 10, "k0", od, "plain")
        dev_plain = {s: _value(points, 10, f"t{s}", od, "plain") / p0 * (1 + s * T) ** 5 - 1 for s in (1, -1)}
        assert max(abs(v) for v in dev_plain.values()) > 5 * max(abs(v) for v in dev.values())


def test_hellmann_feynman_of_the_perturbed_states():
    points = _points()
    hf = riv.hellmann_feynman(points[10])
    assert hf is not None and abs(hf) < 1e-9
    assert riv.hellmann_feynman(points[12]) is None                       # three points only at Omega_S = 12
    # the exact <p1.p2> of the two S bases agree to 1e-8 (run 12: 0.007 442 13)
    a, b = (float(points[s]["k0"]["p1p2_exact"]) for s in (10, 12))
    assert abs(a - b) < 1e-8 and abs(a - 0.00744213) < 1e-7


def test_rule_on_the_stored_points_gives_the_stored_value():
    """The rule's arithmetic, redone here with plain floats from the point files."""
    points = _points()
    res = riv.apply_rule(points)
    assert res["bad"] == [] and res["value_row"] == (12, 8) and res["form"] == "three-point"
    store = json.loads(riv.ED_STORE.read_text())
    s_part = -5 * float(store["values"]["E_D"])
    u_s = 5 * float(store["u"]["E_D"])

    def m3(omega_s, od):
        return (_value(points, omega_s, "k1", od) - _value(points, omega_s, "k-1", od)) / (2 * H)

    def m5(omega_s, od):
        return (8 * (_value(points, omega_s, "k1", od) - _value(points, omega_s, "k-1", od))
                - (_value(points, omega_s, "k2", od) - _value(points, omega_s, "k-2", od))) / (12 * H)

    m = m3(12, 8)
    e0 = _value(points, 10, "k0", 6)
    dev = {s: _value(points, 10, f"t{s}", 6) / e0 * (1 + s * T) ** 5 - 1 for s in (1, -1)}
    terms = {"D_basis": 2 * abs(m - m3(12, 6)), "S_basis": 2 * abs(m3(12, 6) - m3(10, 6)),
             "difference_formula": abs(m5(10, 6) - m3(10, 6)), "scaling": abs(dev[1] - dev[-1]) / (2 * T) * abs(m)}
    assert abs(float(res["M"]) - m) < 1e-12
    for key, value in terms.items():
        assert abs(float(res["u_M_terms"][key]) - value) < 1e-12 + 1e-6 * value, key
    stored = json.loads(riv.OUT_JSON.read_text())
    assert abs(float(stored["values"]["E_iv"]) - (s_part + m)) < 1e-12
    assert abs(float(stored["u"]["E_iv"]) - (u_s + sum(terms.values()))) < 1e-8
    assert stored["rule_outcome"] == "the row Omega_S = 12, Omega_D = 8, three-point"
    # the stretching part is 96 % of the sum's size and the mass-polarization part lowers it by 4 %
    assert 0.0192 < s_part < 0.0193 and -0.0008 < m < -0.0007


def test_diagnostic_pair_outside_the_rule():
    """kappa = +-2h at Omega_S = 12, started after the comparison (13:13:27 UTC) and stored under names
    the rule does not read. With them the five-point derivative exists at the value's bases: it lies
    5.99e-8 above the three-point value of the rule, and the rule's term for the difference formula,
    taken from (10, 6), is 5.99e-8. The value and u are not changed by it."""
    points = _points()
    assert "k2" not in points[12] and "k-2" not in points[12]
    extra = {m: json.loads((riv.ROW_DIR / f"diagnostic_s12_k{m}.json").read_text()) for m in (2, -2)}
    for m, p in extra.items():
        assert p["omega_S"] == 12 and p["quadrature_n"] == 8 and p["rule"] == "log" and p["point"] == f"k{m}"
    res = riv.apply_rule(points)
    for od, expected in ((4, 5.962e-8), (6, 5.986e-8), (8, 5.988e-8)):
        d1 = _value(points, 12, "k1", od) - _value(points, 12, "k-1", od)
        d2 = float(extra[2]["rows"][str(od)]["transformed"]) - float(extra[-2]["rows"][str(od)]["transformed"])
        m3, m5 = d1 / (2 * H), (8 * d1 - d2) / (12 * H)
        assert abs((m5 - m3) - expected) < 2e-11
    assert abs(float(res["u_M_terms"]["difference_formula"]) - 5.986e-8) < 1e-11
    assert abs(m5 + 0.000757410533) < 1e-12                                # five-point M at (12, 8)
    # Hellmann-Feynman at Omega_S = 12 with the five energies
    e = {m: float(points[12][f"k{m}"]["E"]) for m in (1, -1)}
    e.update({m: float(p["E"]) for m, p in extra.items()})
    hf = (8 * (e[1] - e[-1]) - (e[2] - e[-2])) / (12 * H) - float(points[12]["k0"]["p1p2_exact"])
    assert abs(hf) < 1e-9
