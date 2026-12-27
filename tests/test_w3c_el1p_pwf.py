"""W3c run 117: P_pwf's rows of 2³P with Phi's omega decoupled from the channel bases' (helium/checks/w3c/he_el1p_pwf.py;
NOTES.md section 133). Blind to the lead. Tiny omega 2 bases only (never a basis of the rule); about a minute, so slow.
No value of E_L1."""
import os
import sys

import pytest

pytestmark = pytest.mark.slow

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_pwf as F  # noqa: E402


@pytest.fixture(scope="module")
def tiny():
    bases = F.tiny_bases(2, "r4")
    ch = F.channel(2, "r4", bases=bases)
    return bases, ch


def test_coupled_case_equals_pwf_rows(tiny):
    """For omega_Phi = omega_ch the split route gives he_2p_pwf.rows's record (he_2p_pk.Channels' ball route) to every
    stored digit: E2, <Q>, T_Q(0), A1's parts, k0, the residues, the basis limits and every row with check (a)."""
    import he_2p_pwf as pw
    bases, ch = tiny
    mine = F.rows(ch, F.phi(2), F.KS_CHECK)
    with F.Tiny(bases):
        ref = pw.rows(2, "r4", workers=1, ks=F.KS_CHECK, check_k="1")
    assert {f: mine[f] == ref[f] for f in F.FIELDS} == {f: True for f in F.FIELDS}
    assert mine["channels"] == F.TINY and [r["k"] for r in mine["rows"]] == list(F.KS_CHECK)
    a = [r["(a)"] for r in mine["rows"] if "(a)" in r]
    assert len(a) == 1 and all(abs(float(v)) < 1e-60 for v in a[0].values())


def test_decoupled_phi_on_the_same_channels(tiny):
    """Phi(3) on the omega 2 channels: its own k0 (E(Phi(3)) - E_s with the same 2³S state), its own delta psi and
    rows; the channels' data are not changed by attaching a Phi."""
    _, ch = tiny
    s_before = ch["data"]["S"]["s"].str(30) if hasattr(ch["data"]["S"]["s"], "str") else str(ch["data"]["S"]["s"])
    r2, r3 = F.rows(ch, F.phi(2), F.KS_CHECK), F.rows(ch, F.phi(3), F.KS_CHECK)
    assert r3["omega"] == 3 and r3["omega_ch"] == 2 and r3["channels"] == r2["channels"]
    assert r3["N_dpsi"] > r2["N_dpsi"] and r3["E2"] != r2["E2"]
    assert r3["k0"] != r2["k0"] and 0.04 < float(r3["k0"]) < 0.045
    assert all(a[p] != b[p] for a, b in zip(r2["rows"], r3["rows"]) for p in ("B", "A", "Q"))
    s_after = ch["data"]["S"]["s"].str(30) if hasattr(ch["data"]["S"]["s"], "str") else str(ch["data"]["S"]["s"])
    assert s_after == s_before and "b" not in ch["data"]["S"]
