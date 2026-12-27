"""W3c run 120: the sum of P_pwf's and P_ver's rows into rule HE2P-E1's draft estimator
(helium/checks/w3c/he_el1p_sum.py; NOTES.md section 136). Blind to the lead. No matrix is built: synthetic records
with an exact answer, and the stored Phi(7) records of sections 132 to 134 read as an identity between the sum and the
parts' own readers (only differences are checked). No value of E_L1."""
import copy
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p as E1  # noqa: E402
import he_el1p_sum as S  # noqa: E402


def test_fake_exact():
    """Pure 2³S poles in both formats (P_pwf's simple poles, P_ver's double pole, at two k0), c_L offsets and
    pole-free Pe and De parts: the estimator on the sum meets the exact I1 in both delta psi forms; the sum equals the
    parts' readers summed; the k = 0 sum equals the hand formula in both <P^2> conventions."""
    out = S.fake(show=False)
    for form, v in out.items():
        assert abs(v["error"]) < mp.mpf("1e-9"), form
        assert abs(v["error_a"]) < mp.mpf("1e-9") and abs(v["error_b"]) < mp.mpf("1e-9"), form
        assert abs(v["lin sum - parts"]) < mp.mpf("1e-30"), form
        for key, d in v["k = 0 - by hand"].items():
            assert abs(d) < mp.mpf("1e-25"), (form, key)
        g = v["guards"]
        assert g["g1"][1] is True and abs(g["g1"][0] - mp.mpf("5e-4")) < mp.mpf("1e-25")
        assert v["g1 at 2e-3"][1] is False
        assert g["g2"][1] is True and g["k0"][1] is True
        assert g["g3"][1] is None           # the synthetic records carry no guard fields
    # the forms differ only by delta psi's residue: B - A = (res_B - res_A) k0 ln k0, exactly as the pole parts give
    d_exact = out["B"]["exact"] - out["A"]["exact"]
    k0 = mp.mpf(S.FAKE["k0 pwf"])
    want = (mp.mpf(S.FAKE["residue"]["B"]) - mp.mpf(S.FAKE["residue"]["A"])) * k0 * mp.log(k0)
    assert abs(d_exact - want) < mp.mpf("1e-30")


def test_conventions():
    """Each part's rows and pole as he_el1p_sum.parts gives them: P_pwf's k T_u with residue_u at its own k0, P_ver's
    k (p_L - c_L) with (-alpha W_S/N, beta W_S/N) at P_ver's k0; the estimator's sum of single parts equals the sum."""
    pwf, pver, _ = S.fake_records()
    ps = S.parts(pwf, pver, "B")
    assert sorted(ps) == ["pwf B", "pwf Q", "ver De", "ver Pe", "ver S"]
    assert ps["pwf B"][1] == (mp.mpf(S.FAKE["residue"]["B"]), 0, mp.mpf(S.FAKE["k0 pwf"]))
    assert ps["ver S"][1] == (-mp.mpf(S.FAKE["alpha W_S/N"]), mp.mpf(S.FAKE["beta W_S/N"]), mp.mpf(S.FAKE["k0 ver"]))
    assert ps["ver Pe"][1] is None and ps["ver De"][1] is None
    k = next(iter(E1.grid()))
    kk = mp.mpf(k)
    # 3S: full minus smooth is the pole in section 48's convention, times k
    al, be, k0 = ps["ver S"][1]
    f, s = ps["ver S"][0][k]
    assert abs((f - s) - kk * (al / (k0 - kk) + be / (k0 - kk) ** 2)) < mp.mpf("1e-25")
    # Pe: c_L subtracted, full = smooth
    f, s = ps["ver Pe"][0][k]
    a, kp = (mp.mpf(x) for x in S.FAKE["free"]["Pe"])
    assert f == s and abs(f - kk * a / (kp - kk)) < mp.mpf("1e-25")
    rows, poles = S.assemble(pwf, pver, "B")
    assert len(poles) == 3 and set(rows) == set(E1.grid())
    tot = sum(E1.estimate(r, S.zero_constants(), poles=[p] if p else [])["I1"] for r, p in ps.values())
    assert abs(tot - E1.estimate(rows, S.zero_constants(), poles=poles)["I1"]) < mp.mpf("1e-30")


def test_refusals():
    """Records of different Phi, a missing or wrong channel, a missing or repeated node, a missing field."""
    pwf, pver, _ = S.fake_records()

    def bad(p, v, words):
        with pytest.raises(ValueError, match=words):
            S.assemble(p, v)

    v = dict(pver)
    del v["De"]
    bad(pwf, v, "channels")
    v = dict(pver)
    v["De"] = pver["Pe"]
    bad(pwf, v, "is channel Pe")
    p = copy.deepcopy(pwf)
    p["omega"] = 6
    bad(p, pver, "omega")
    v = copy.deepcopy(pver)
    v["Pe"]["E"] = "-2.1"
    bad(pwf, v, "E differ")
    v = copy.deepcopy(pver)
    for L in S.CHANNELS:
        v[L]["<P^2>"] = "4.1"
    bad(pwf, v, "P\\^2")
    p = copy.deepcopy(pwf)
    p["rows"] = p["rows"][1:]
    bad(p, pver, "P_pwf: node")
    v = copy.deepcopy(pver)
    v["S"]["rows"].append(dict(v["S"]["rows"][0]))
    bad(pwf, v, "given twice")
    p = copy.deepcopy(pwf)
    del p["residue"]["Q"]
    bad(p, pver, "part Q missing")
    v = copy.deepcopy(pver)
    del v["S"]["beta W_S/N"]
    bad(pwf, v, "beta W_S/N missing")
    with pytest.raises(ValueError, match="form"):
        S.parts(pwf, pver, "C")
    p = copy.deepcopy(pwf)
    p["rows"] = [r for r in p["rows"] if r["k"] != "0"]
    with pytest.raises(ValueError, match="k = 0"):
        S.at_zero(p, pver)


def test_stored_identity():
    """The stored Phi(7) records at omega_ch 2 (sections 132 to 134): the sum through the estimator with every constant
    0 equals the parts' readers summed (differences only); the two 3S bases' k0 differ in their last digits; P_pwf's
    driver guards are present and small."""
    out = S.stored(show=False)
    for form, d in out["diff"].items():
        assert abs(d) < mp.mpf("1e-30"), form
    p = out["pieces"]
    assert mp.mpf("1e-9") < abs(p["k0 pwf - k0 ver"]) < mp.mpf("1e-7")
    assert p["sizes"]["ver"] == {"S": 336, "Pe": 145, "De": 365}
    assert p["sizes"]["pwf"] == {"S": 176, "Pe": 145, "De": 417}
    assert abs(p["<P^2>_N/2"] - sum(p["c_L"].values())) == 0
    g = out["guards"]
    (e_max, e_n, failed), ok = g["g3"]
    assert ok is True and e_n == 3 and not failed and e_max < mp.mpf("1e-90")
    assert g["(a)"][0][1] == 9 and g["(a)"][0][0] < mp.mpf("1e-60")
    assert g["k0"][1] is True


def test_g1_decoupled_records():
    """Run 120 after the first push: P_pwf's k = 0 records in he_el1p_sum_k0/ (the driver's operations at the node
    '0', Phi decoupled from chan_for's r2xa channels) read with P_ver's stored records: every record pairs with both
    P_ver pairings, the two forms' g1 differ by exactly T_B(0) - T_A(0), and the two <P^2> conventions by c_N."""
    files = [f for f in os.listdir(S.K0_DIR) if f.endswith(".json")] if os.path.isdir(S.K0_DIR) else []
    if not files:
        pytest.skip("no k = 0 records")
    out = S.g1_read(show=False)
    seen = {}
    for r in out:
        seen.setdefault((r["omega_ch"], r["omega_phi"]), set()).add(r["pairing"])
    assert len(seen) == len(files)          # every record pairs at least once
    for (oc, om), prs in seen.items():
        if om in (6, 7):                    # P_ver's stored records hold both pairings there
            assert prs == {"plain", "richer"}, (oc, om)
    for r in out:
        assert abs((r["g1 B"] - r["g1 A"]) - r["T_B(0) - T_A(0)"]) < mp.mpf("1e-25")
        assert abs((r["g1 B"] - r["g1 B rows' convention"]) - r["c_N"]) < mp.mpf("1e-25")
        assert mp.mpf("-5.87") < r["P_L1(0)"] < mp.mpf("-5.86")
