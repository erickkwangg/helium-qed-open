"""W3c run 78: P_pwf's delta psi part of 2³P with steep functions on the p electron in delta psi's basis
(helium/checks/w3c/he_2p_pwf_ps.py; NOTES.md section 93). Blind to the lead. The fast test checks the new columns of the
channel source matrices by an exact identity; the stored-rows test reads the omega 4 rows; the fit test reads the dense
omega 4 rows on two channel ladders (he_2p_pwf_ps_fit.py); the slow test redoes a small row set and ties run 69's set to
run 70's code (he_2p_pwf.rows)."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_pwf_ps as ps  # noqa: E402


def test_length_identity_on_the_psteep_columns():
    # sum_L W_L (B_L e_j)^T S_L^-1 l_L = -6 <F_j|Phi> - <F_j|R . grad Phi> (over pi^2) on channel bases that hold
    # R Phi's length functions: the channel code's velocity columns for the p-steep functions (kappa 8 and 32768 on the
    # x1 electron) against he_2p_dpsi.rgrad with he_pl1_ver.vec_dot
    r = ps.check_length(2, prungs=(0, 6), n_old=2)
    items = r["items"]
    assert sum(it["psteep"] for it in items) == 48 and len(items) == 50
    for it in items:
        assert it["rel"] < mp.mpf(10) ** -38, it["prim"]
    assert any(abs(it["lhs"]) > 1e-3 for it in items if it["psteep"])          # not a trivially small column


def test_stored_omega_4_rows():
    path = os.path.join(ps.ROWS_DIR, "r4_w4.json")
    r = json.load(open(path))
    assert r["N_dpsi"] == {"0": 238, "p": 406}
    assert mp.mpf(r["(R) worst relative gap to run 70"]) < mp.mpf(10) ** -18      # run 69's set: run 70's rows
    one = [e for e in r["rows"] if e["k"] == "1"][0]
    for k, v in one["(a)"].items():
        assert abs(mp.mpf(v)) < mp.mpf(10) ** -60, k
    zero = [e for e in r["rows"] if e["k"] == "0"][0]
    for f in ("A", "B"):
        assert abs(mp.mpf(zero[f + "p"]) - mp.mpf(zero[f + "0"])) < 1e-4     # small at k = 0 (run 77's td0_check)


@pytest.mark.slow
def test_small_rows_against_run_70_code():
    import he_2p_pwf as pw
    r = ps.rows(2, "none", workers=2, ks=("0", "1", "100"), prungs=(0, 3))
    ref = pw.rows(2, "none", workers=2, ks=("1",))
    row = [e for e in r["rows"] if e["k"] == "1"][0]
    for f in ("A", "B"):
        assert abs(mp.mpf(row[f + "0"]) / mp.mpf(ref["rows"][0][f]) - 1) < mp.mpf(10) ** -18, f
    for k, v in row["(a)"].items():
        assert abs(mp.mpf(v)) < mp.mpf(10) ** -60, k
    assert r["N_dpsi"]["p"] - r["N_dpsi"]["0"] == 48


def test_fit_of_the_dense_omega_4_rows():
    # W(k) = k [k dT_d - dA1] on the r2 and half channel ladders (stored rows): section 43's offset form gives the same
    # D-type change on both ladders, and its offset a is the stored change of the basis gap (limit - direct)
    import he_2p_pwf_ps_fit as fit
    ds = {}
    for name in ("r2_w4_dense", "half_w4_dense"):
        t = fit.table(name, forms=("B",))
        c, res = t["fits"]["B"]["by form"][("D + a k + (E + F ln k)/sqrt k", 300, 30000)]
        assert res < 1e-3
        assert abs(c[1] / t["gap change"]["B"] - 1) < 0.05, name
        ds[name] = c[0]
    assert abs(ds["r2_w4_dense"] - ds["half_w4_dense"]) < 1e-3
    assert -0.025 < ds["half_w4_dense"] < -0.020
