"""W3c run 126: the pre-check of the DGX Spark's arithmetic for rule HE2P-E1's set C4 (helium/checks/w3c/
spark_precheck.py; NOTES.md section 143). Blind to the lead. It reads no row and forms no value of E_L1. About 40 s
(Phi(6) and Phi(7) are built once), so marked slow.

test_stored_c4_fields_remade compares this machine's strings with the stored C4_verPe records, made in the sandbox
(x86-64). If the DGX Spark's pre-check ever fails and those records are remade there (task W3c4), this test is expected
to fail on x86-64 machines; record that in the journal and change the test then."""
import os
import sys

import pytest

pytestmark = pytest.mark.slow

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el1p_pver as P  # noqa: E402
import he_el1p_rows as R  # noqa: E402
import spark_precheck as SP  # noqa: E402


@pytest.fixture(scope="module")
def phis():
    """Phi(6) and Phi(7) made as the job makes them: after the set's bases (which install the ladders)."""
    import he_el1p_rule as rule
    rule.bases(SP.SET)
    return {om: P.phi(om) for om in SP.PHIS}


def test_phi_fields_are_the_headers():
    """phi_fields gives the three fields he_el1p_rows.header writes, on R.SMOKE's tiny 3Pe channel with Phi(2)."""
    L, och, lad, var, n = next(s for s in R.SMOKE if s[0] == "Pe")
    basis = P.basis_of(L, och, lad, var)[:n]
    ch = P.channel(L, och, lad, var, 1, basis=basis)
    ph = P.phi(2)
    head, _ = R.header(ch, ph, P.attach(ch, ph))
    assert SP.phi_fields(ph) == {f: head[f] for f in SP.FIELDS}


def test_stored_c4_fields_remade(phis):
    """On this machine Phi(6) and Phi(7) give the stored C4_verPe records' E, <H_B> and <P^2> strings."""
    res, ok, lines = SP.check(phi=phis.get)
    assert ok and lines[-1] == "all equal: True"
    assert [om for om, _ in res] == [6, 7]
    assert all(e for _, c in res for _, _, e in c.values())


def test_a_changed_string_is_caught(phis, monkeypatch):
    """A stored string with its last digit changed fails the check, which prints both strings."""
    real = SP.stored

    def off(om, n=SP.SET, part=SP.PART):
        f, made = real(om, n, part)
        f = dict(f)
        s = f["<P^2>"]
        f["<P^2>"] = s[:-1] + ("1" if s[-1] == "0" else "0")
        return f, made

    monkeypatch.setattr(SP, "stored", off)
    res, ok, lines = SP.check(phis=(6,), phi=phis.get)
    assert not ok and lines[-1] == "all equal: False"
    assert sum("<P^2>: equal False (here" in x for x in lines) == 1
    assert sum(": equal True" in x for x in lines) == 2
