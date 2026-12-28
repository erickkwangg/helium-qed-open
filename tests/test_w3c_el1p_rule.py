"""W3c run 124: rule HE2P-E1's code (helium/checks/w3c/he_el1p_rule.py; NOTES.md section 140).

No helium row: the sets' bases are function lists (no matrix), and the value, u terms and guards run on he_el1p_sum's
synthetic records with exact constants. The rule's rows are task W3c4's (DGX Spark)."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, os.path.abspath(HERE))

import he_el1p_rule as r  # noqa: E402

STEPS = ("u_phi", "u_ch", "u_sep", "u_ladder", "u_extra", "u_steep")


def keys(basis):
    return set(map(repr, basis))


def test_sizes_are_section_128s():
    s = r.sizes(("M5", "C4", "Q4"))
    assert s["C4"] == {"S": 842, "Pe": 546, "De": 1550}          # section 128's table, omega 4
    assert s["M5"] == {"S": 1099, "Pe": 770, "De": 2174}         # omega 5
    assert s["Q4"]["De"] == 1982                                 # section 128: the four-set 3De basis on r2xq


def test_bases_are_the_drivers_own():
    import he_el1p_pver as P
    for n in ("C4", "M5", "X4"):
        spec, b = r.SETS[n], r.bases(n)
        assert b["S"] == list(P.s_basis(spec["omega_ch"], spec["ladder"], r.s_words(spec)))
        for L in ("Pe", "De"):
            assert b[L] == list(P.basis_of(L, spec["omega_ch"], spec["ladder"], r.pd_words(spec)[L]))


def test_each_step_set_changes_only_its_own_thing():
    b = {n: r.bases(n) for n in ("C4", "Q4", "QL4", "X4") + r.STEEP_SETS}
    for n in r.STEEP_SETS:
        assert b[n]["Pe"] == b["C4"]["Pe"] and b[n]["De"] == b["C4"]["De"]
        assert keys(b["C4"]["S"]) < keys(b[n]["S"])
    assert b["QL4"]["Pe"] == b["Q4"]["Pe"] and b["QL4"]["De"] == b["Q4"]["De"]
    for n in ("Q4", "X4"):
        for L in r.CH:
            assert keys(b["C4"][L]) < keys(b[n][L])
    assert keys(b["Q4"]["S"]) < keys(b["QL4"]["S"])
    m5, x5 = r.bases("M5"), r.bases("X5S")
    assert m5["Pe"] == x5["Pe"] and m5["De"] == x5["De"] and keys(m5["S"]) < keys(x5["S"])


def test_jobs_and_commands():
    lines = r.commands(show=False)
    assert len(lines) == len(set(lines)) == 25
    for n, spec in r.SETS.items():
        assert sum(f" {n} " in ln for ln in lines) == len(spec["ver"]) + (1 if spec["pwf"] else 0)
    assert not any("value" in ln for ln in lines)


def test_no_value_without_the_records(tmp_path):
    with pytest.raises(FileNotFoundError):
        r.value(get=lambda n, part, om: r.load(n, part, om, out_dir=str(tmp_path)), show=False)


def test_pipeline_on_synthetic_records():
    mp.mp.dps = 40
    out, store = r.fake(show=False)
    exact = store[("M5", "exact", 7)]["B"][0]
    assert abs(out["I1"] - exact) < mp.mpf("1e-9")
    assert abs(out["E_L1"] - 2 * exact / (3 * mp.pi)) < mp.mpf("1e-9")
    assert all(out["u"][k] < mp.mpf("1e-9") for k in STEPS)
    assert out["u"]["u_tail"] > r.U_CAL and out["u"]["u_tail"] - r.U_CAL < mp.mpf("1e-9")
    assert out["passed"]
    assert out["guards"]["g3"][1] is None          # the synthetic records hold no guard (e)


def test_a_known_step_comes_back_as_its_u_term():
    mp.mp.dps = 40
    out, _ = r.fake({("X4", "verPe"): "0.01"}, show=False)
    step = mp.mpf("0.01") * mp.mpf("0.05") * mp.log(20)        # d k0 ln|k0| at the free pole k0 = -0.05
    assert abs(out["u"]["u_extra"] - 2 * step) < mp.mpf("1e-10")
    assert all(out["u"][k] < mp.mpf("1e-9") for k in STEPS if k != "u_extra")
    assert out["passed"]                            # g6 compares 3S's extra step only


def test_g6_fails_when_the_omega5_step_is_larger():
    out, _ = r.fake({("X5S", "verS"): "1e-4"}, show=False)
    assert out["guards"]["g6"][1] is False and not out["passed"]


def test_d1_band():
    w = r.CHECK_WINDOWS
    res = dict(zip(w, map(mp.mpf, ("0.02", "-0.01", "0.03", "0.00", "-0.04", "0.01"))))
    bias = dict(zip(w, map(mp.mpf, ("-2.5", "-1.4", "-0.5", "-0.2", "0.06", "-0.4"))))
    U, lo, hi = r.d1_band(res, bias, mp.mpf("0.99"), mp.mpf("-0.045"), mp.mpf("0.006"), mp.mpf("0.0026"))
    assert abs(lo - mp.mpf("-0.0406")) < 1e-25 and abs(hi - mp.mpf("0.045")) < 1e-25
    assert abs(U - (mp.mpf("0.09") + mp.mpf("0.0026"))) < 1e-25
    U2, _, _ = r.d1_band({k: mp.mpf("-0.045") for k in w}, {k: mp.mpf(0) for k in w}, 1, mp.mpf("-0.045"),
                         mp.mpf("0.006"), mp.mpf("-0.0026"))
    assert abs(U2 - mp.mpf("0.0086")) < 1e-25      # then kappa rho's half range and the T2 steps' size


def test_d1_check_on_synthetic_records():
    """The direct check's plumbing (he_el1p_formula.from_records and check through d1_check) on synthetic records with
    the X panel: pure poles have D_fit = D1, so each residual is minus He⁺'s and 2p's biases."""
    import he_el1p_formula as fm
    import he_el1p_rows as R
    import he_el1p_sum as su
    mp.mp.dps = 40
    xs = tuple(k for _, _, k in R.nodes(("X",)))
    pwf, pver, exact = su.fake_records(su.FAKE, extra=xs)
    c = exact["B"][1]
    res, bias = r.d1_check(pwf, pver, c, {"D1pr": c["D1"]}, 1)
    b2 = fm.part_bias(1)
    worst = max(abs(res[w] + bias[w] + b2[(r.MAIN_FORM, w)]) for w in r.CHECK_WINDOWS)
    assert worst < mp.mpf("1e-6"), worst

