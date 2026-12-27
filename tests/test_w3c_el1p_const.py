"""W3c run 121: Phi's large-k constants of P_L1 for 2³P for rule HE2P-E1's draft (helium/checks/w3c/he_el1p_const.py;
NOTES.md section 137). Blind to the lead. Exact sums on small trial states against stored tables, the stored D1,pr
records against their parts, and the constants' dict as the draft estimator takes it. No row, no value of E_L1."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p as E1  # noqa: E402
import he_el1p_const as C  # noqa: E402


@pytest.fixture(scope="module")
def cusps():
    return {om: C.cusp(om) for om in (2, 3, 4)}


def test_cusp_against_section52(cusps):
    """d, c, c/Z - 1 and rho on Phi(2), Phi(3), Phi(4) equal section 52's table (he_2p_b2_output.txt) at every printed
    digit; dev = 2 + rho - 2c/Z holds exactly (section 42's B1(psi) in the moments)."""
    tab = C.b2_table()
    for om, cu in cusps.items():
        b = C.bc(cu)
        t = tab[om]
        assert C._agree(b["d"], t["d"]) and C._agree(C._mpf(cu["c"]), t["c"]), om
        assert C._agree(b["cz"], t["cz"]) and C._agree(b["rho"], t["rho"]), om
        assert cu["dev"] - (2 + cu["rho"] - 2 * cu["c"] / C.Z) == 0, om


def test_printed_bc_against_section122(cusps):
    """The printed B1 = sqrt2 Z^2 d/4 and C1 = Z^3 d/4 equal section 122's table, and d its stored dsum."""
    import json
    gap = json.load(open(C.GAP_ROWS))
    for om, (b1s, c1s) in C.S122.items():
        b = C.bc(cusps[om])
        assert C._agree(b["B1pr"], b1s) and C._agree(b["C1pr"], c1s), om
        assert abs(b["d"] - mp.mpf(gap["4 r4"]["phis"][str(om)]["dsum"])) < mp.mpf("1e-20"), om


def test_cusp_forms_orders(cusps):
    """B1(Phi)/B1 - 1 = -dev is second order in the cusp error (below 1e-5 here, where c/Z - 1 is 1e-4 to 1e-3), and
    C1(Phi)/C1 - 1 = 3(c/Z - 1) - 2 rho; for an exact cusp (c = Z, rho = 0) both forms give the printed constants."""
    for om, cu in cusps.items():
        b = C.bc(cu)
        assert abs(b["B1"] / b["B1pr"] - 1) < mp.mpf("1e-5") < abs(b["cz"]), om
        assert abs(b["C1"] / b["C1pr"] - 1 - (3 * b["cz"] - 2 * b["rho"])) < mp.mpf("1e-30"), om
    ex = dict(cusps[2])
    ex["c"], ex["rho"], ex["dev"] = C.Z * ex["c"] / ex["c"], 0 * ex["rho"], 0 * ex["dev"]
    b = C.bc(ex)
    assert b["B1"] == b["B1pr"] and b["C1"] == b["C1pr"]


def test_d1pr_records():
    """The stored D1,pr records on the rule's delta psi (psteep_set(r4, 3); omega 4 to 6 from section 92's run, 7 from
    this run) equal the sum of their parts with run 76's first-order terms, in both forms, to the 15-digit parse of
    those terms."""
    for om in (4, 5, 6, 7):
        parts, src = C.d1pr_parts(om)
        for f in ("B", "A"):
            p = parts[f]
            # the stored D1_b fields hold run 76's terms as parsed at mpmath's default 15 digits (he_2p_t2.rows calls
            # run76_first_order before one_row sets the precision): about 1e-14, the same in both forms
            assert abs(p["stored"] - p["D1pr"]) < mp.mpf("1e-13"), (om, f)
        rec, _ = C.d1pr(om)
        assert rec["N_psteep"] == 168 and rec["N"] == rec["N_phi"] + 168 + 168, om     # run 69's 168 steep functions
        assert (src == "he_el1p_const_rows.json") == (om == 7)


def test_kappa_g():
    """g = kappa rho over section 122's ranges: on Phi(7)'s rho (-3.918e-5) form (B) gives section 122's g(Phi(7)),
    -0.053 to -0.042 with the cusp model's kappa and -0.039 to -0.029 with the printed C1's (omega 5 basis)."""
    mp.mp.dps = 30
    rho7 = mp.mpf("-3.9183e-5")
    lo, hi, mid, half = C.kappa_g(rho7, "B", "cusp", 5)
    assert abs(lo - mp.mpf("-0.0534")) < mp.mpf("1e-3") and abs(hi - mp.mpf("-0.0415")) < mp.mpf("1e-3")
    assert mid == (lo + hi) / 2 and half == (hi - lo) / 2 > 0
    lo, hi, _, _ = C.kappa_g(rho7, "B", "printed", 5)
    assert abs(lo - mp.mpf("-0.0386")) < mp.mpf("1e-3") and abs(hi - mp.mpf("-0.0293")) < mp.mpf("1e-3")


def test_constants_dict(cusps):
    """constants() gives the estimator's dict: A1 from a P_pwf record's A1 direct parts, B1 and C1 by the model, and
    D1 = D1,pr + g; the estimator's answer to D1 is section 129's -13.470."""
    pwf = {"A1 direct": {"B": "-16.1", "A": "-16.2", "Q": "-15.9"}}
    rec, _ = C.d1pr(4)
    for model in ("cusp", "printed"):
        c = C.constants(4, "B", model, pwf=pwf, cu=cusps[4])
        assert c["A1"] == mp.mpf("-16.1") + mp.mpf("-15.9")
        assert abs(c["D1"] - c["D1pr"] - c["g"]) < mp.mpf("1e-30") and abs(c["D1pr"] - mp.mpf(rec["D1_b_B"])) < mp.mpf("1e-13")
        b = C.bc(cusps[4])
        assert (c["B1"], c["C1"]) == ((b["B1"], b["C1"]) if model == "cusp" else (b["B1pr"], b["C1pr"]))
    rows = {k: (mp.mpf(0), mp.mpf(0)) for k in E1.grid()}
    sl = E1.slopes(rows, {n: c[n] for n in ("A1", "B1", "C1", "D1")})
    assert abs(sl["D1"] + mp.mpf("13.470")) < mp.mpf("5e-4") and abs(sl["A1"] + 1) < mp.mpf("1e-17")


def test_t2_steps():
    """Section 92's T2 steps at omega 5 from the stored records: r4x's rung 7 is r4's whole set, the s ladder's tail
    (rungs 8 and 9 plus the geometric rest at their ratio, about 1/4) is +0.0025 in both forms, the c <= 2 step
    +0.0002 and the degree 5 step -5e-5."""
    st = C.t2_steps()
    assert st["check rung 7 = r4"] == 0 and abs(st["ratio 9/8"] - mp.mpf("0.2532")) < mp.mpf("1e-4")
    for f in ("B", "A"):
        assert abs(st[f]["tail"] - mp.mpf("0.002527")) < mp.mpf("2e-6"), f
        assert abs(st[f]["c2"] - mp.mpf("0.000202")) < mp.mpf("2e-6"), f
        assert abs(st[f]["deg5"] + mp.mpf("0.0000478")) < mp.mpf("1e-6"), f
    c0 = C.constants(4, "B", "cusp", cu=C.cusp(4))
    c1 = C.constants(4, "B", "cusp", cu=C.cusp(4), t2_tail=True)
    assert abs(c1["D1"] - c0["D1"] - st["B"]["tail"] - st["B"]["c2"]) < mp.mpf("1e-30")


def test_u_bc_linear(cusps):
    """u_BC by the slopes equals the estimator run twice on the same (zero) rows with the two pairs of constants."""
    rows = {k: (mp.mpf(0), mp.mpf(0)) for k in E1.grid()}
    tot, parts = C.u_bc(4, "B", cu=cusps[4])
    a = C.constants(4, "B", "cusp", cu=cusps[4])
    b = C.constants(4, "B", "printed", cu=cusps[4])
    for c in (a, b):
        c["A1"] = mp.mpf(0)
    d = E1.estimate(rows, b)["I1"] - E1.estimate(rows, a)["I1"]
    assert abs(d - tot) < mp.mpf("1e-25") and abs(mp.fsum(parts.values()) - tot) < mp.mpf("1e-30")


def test_gap_record():
    """Section 122's build with psteep_set(r4, 3) in delta psi (this run's record): Phi(4)'s T2 equals section 92's
    p-steep record at omega 4 (the same delta psi) at every stored digit, and kappa's range ends move by at most 10
    against section 122's record without the set (in form (B), whose kappa is 750 to 1 900, by under 1.5 %), and every
    dg by under 0.01."""
    import json
    rec = json.load(open(C.GAP_PSTEEP_ROWS))["4 r4"]
    lad = json.load(open(C.T2_LADDER_ROWS))["4 r4 deg 3 c 1 + psteep r4 deg 3"]
    assert rec["N_dpsi"] == 406
    for f in ("B", "A"):
        assert mp.mpf(rec["phis"]["4"]["T2"][f]) == mp.mpf(lad[f"T2_{f}"]), f
    _, sn, so = C.gap_read(show=False)
    for key in sn:
        for a in sn[key]:
            for i in (0, 1):
                n, o = sn[key][a]["kappa"][i], so[key][a]["kappa"][i]
                assert abs(n - o) < 10, (key, a, i)
                if key[0] == "B":
                    assert abs(n - o) < mp.mpf("0.015") * abs(o), (key, a, i)
            assert abs(sn[key][a]["dg"][0] - so[key][a]["dg"][0]) < mp.mpf("0.01"), (key, a)


def test_t2_steps_rule():
    """Section 92's two T2 steps at Phi(7) on the rule's delta psi (this run's records, after its push): r4x's rungs 8
    and 9 add +0.002342 in both forms (omega 5 without psteep: +0.002365), the tail with its geometric rest +0.002503
    (omega 5: +0.002527), the c <= 2 step +0.000136 (omega 5: +0.000202); D1 with t2_tail "rule" takes their sum."""
    d = C.t2_steps_rule(7)
    w5 = C.t2_steps()
    for f in ("B", "A"):
        assert abs(d[f]["rungs 8, 9"] - mp.mpf("0.0023422")) < mp.mpf("1e-6"), f
        assert abs(d[f]["tail"] - mp.mpf("0.0025027")) < mp.mpf("1e-6"), f
        assert abs(d[f]["c2"] - mp.mpf("0.000136")) < mp.mpf("1e-6"), f
        assert abs(d[f]["tail"] + d[f]["c2"] - w5[f]["tail"] - w5[f]["c2"]) < mp.mpf("1e-4"), f
    cu = C.cusp(2)          # any Phi's cusp sums: the difference of the two D1 does not depend on them
    c0 = C.constants(7, "B", "cusp", cu=cu)
    c1 = C.constants(7, "B", "cusp", cu=cu, t2_tail="rule")
    assert abs(c1["D1"] - c0["D1"] - d["B"]["tail"] - d["B"]["c2"]) < mp.mpf("1e-30")
