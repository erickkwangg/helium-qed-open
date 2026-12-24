"""W3c run 34: rule HE-EL applied (he_el.py; NOTES.md section 46). E_L(2³S) = E_L1 + E_L2 + E_L3 with u = u_psi + u_rest.

The first test reads the stored outputs only (fast). The second runs he_el.py again on the stored rows (about 40 s, so it
is marked slow) and checks that it prints what he_el_output.txt holds.
"""
import io
import os
import re
import sys
from contextlib import redirect_stdout

import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)


def _text(name):
    return open(os.path.join(W3C, name), encoding="utf-8").read()


def test_stored_output_adds_up():
    out = _text("he_el_output.txt")
    mp.mp.dps = 30
    parts = {p: mp.mpf(v) for p, v in re.findall(r"^  (E_L\d): (\S+)  u ", out, re.M)}
    assert set(parts) == {"E_L1", "E_L2", "E_L3"}
    # each part as its own rule printed it
    assert re.search(r"E_L1\(2³S\) = " + re.escape(mp.nstr(parts["E_L1"], 9)), _text("he_el1_output.txt"))
    assert "E_L2(2³S) = " + mp.nstr(parts["E_L2"], 9) in _text("he_el2_output.txt")
    assert "E_L3(2³S) = " + mp.nstr(parts["E_L3"], 10) in _text("he_el3_output.txt")
    total = mp.mpf(re.search(r"\*\*E_L\(2³S\) = (\S+) with u (\S+)\*\*", out).group(1))
    u = mp.mpf(re.search(r"\*\*E_L\(2³S\) = (\S+) with u (\S+)\*\*", out).group(2))
    assert abs(total - mp.fsum(parts.values())) < mp.mpf("2e-6")
    upsi, urest = (mp.mpf(x) for x in re.search(r"u = u_psi (\S+) \+ u_rest (\S+)", out).groups())
    assert abs(u - (upsi + urest)) < mp.mpf("2e-3")
    cands = re.search(r"u_psi = max\(\|D6\| \+ \|D7\| = (\S+), 2\|D7\| = (\S+), 2 sum t = (\S+)\) = (\S+)", out).groups()
    c = [mp.mpf(x) for x in cands]
    assert c[3] == max(c[:3])
    assert "all guards pass" in out


@pytest.mark.slow
def test_rule_reproduces_stored_output():
    import he_el
    buf = io.StringIO()
    with redirect_stdout(buf):
        res = he_el.main()
    stored = _text("he_el_output.txt")
    new = [line for line in buf.getvalue().split("\n") if line.strip()]
    assert new and all(line in stored for line in new)
    assert all(res["guards"].values())


def test_omega8_diagnostic_inputs_stored():
    """Section 47's inputs: E_L3's rows at omega_psi 8 on rule HE-E3's grid, and psi's own A3 at omega_psi 8."""
    import json
    import he_d3_own
    import he_el2
    d = json.load(open(os.path.join(W3C, "he_el3_rows", "densex_o5_w8.json")))
    assert d["omega_psi"] == 8 and d["omega"] == 5 and d["ladder"] == "densex"
    assert {r["k"] for r in d["rows"]} == set(he_el2.weights())
    assert max(float(r["rad"]) for r in d["rows"]) < 1e-30
    assert abs(he_d3_own.a3_own_runs()[8] - (-49.768129240384)) < 1e-12
