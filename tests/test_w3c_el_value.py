"""W3c run 34: rule HE-EL applied (he_el.py; NOTES.md section 46). E_L(2³S) = E_L1 + E_L2 + E_L3 with u = u_psi + u_rest.

The first test reads the stored outputs only (fast). The second runs he_el.py again on the stored rows (about 40 s, so it
is marked slow) and checks that it prints what he_el_output.txt holds, number by number, to the machine's noise.

W3c run 41: CI at 6796180 failed in the second test on a runner whose CPU lacks AVX512. ψ's own A₂, C and D (he_own_d's
float64 quadrature) then differ in their last bits (A₂ by 1.3e-11, D by 1.2e-10 at omega_psi 7), because numpy's exp,
expm1 and log1p take other code paths; rule HE-E2's k integral up to 1e4 amplifies that to 7e-7 in I2 (half7), as run 25
found for tests/test_w3c_el2_value.py. Reproduced on an AVX512 machine with NPY_DISABLE_CPU_FEATURES=X86_V4: the same
S(6), S(7) and D7 as CI, and guard gA false for E_L2, whose exact line match the noise breaks. So the test compares
numbers with run 25's tolerance (NOISE), and gA's comparison (he_el.lines_in) takes the same tolerance here. The rule's
code, values and u are unchanged.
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

NUM = re.compile(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?")
NOISE = 5e-6          # tests/test_w3c_el2_value.py's allowance (run 25): 7.4e-7 seen in I2 and E_L2, far below u


def _text(name):
    return open(os.path.join(W3C, name), encoding="utf-8").read()


def _last_unit(s):
    """One unit in the last printed digit of the number string s."""
    mant, _, exp = s.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** (int(exp or 0) - dec)


def _close(a, b):
    """Line a equals line b with every number within 1e-9 relative, one unit in b's last digit, or NOISE."""
    if NUM.sub("#", a) != NUM.sub("#", b):
        return False
    for sx, sy in zip(NUM.findall(a), NUM.findall(b)):
        x, y = float(sx), float(sy)
        if abs(x - y) > max(1e-9 * max(abs(x), abs(y)), 1.01 * _last_unit(sy), NOISE) + 1e-30:
            return False
    return True


def _lines_close(text, stored):
    """he_el.lines_in to the machine's noise: every non-empty line of text is close to a line of stored."""
    old = [line for line in stored.split("\n") if line.strip()]
    new = [line for line in text.split("\n") if line.strip()]
    return bool(new) and all(any(_close(a, b) for b in old) for a in new)


def test_close_comparison():
    """The tolerant comparison: CI's lines at 6796180 (no AVX512) pass, a change beyond the noise does not."""
    stored = _text("he_el_output.txt")
    ci = ["  E_L2: 335.7900406  u 0.361  (its rule's psi term 0.323, the rest 0.0384)",
          "  E_L on each psi (the parts' omega-study rows: E_L1 h7sn, E_L2 half n, E_L3 o5wn): S(5) -804.5441107, "
          "S(6) -804.3798139, S(7) -804.3691403",
          "  steps of the sum: D6 = 0.164297, D7 = 0.0106736"]
    assert all(line not in stored for line in ci)
    assert _lines_close("\n".join(ci), stored)
    assert not _lines_close("  steps of the sum: D6 = 0.164297, D7 = 0.0107739", stored)
    assert not _lines_close("  E_L2: 335.7900406  u 0.363  (its rule's psi term 0.323, the rest 0.0384)", stored)
    assert not _lines_close("  E_L2: 335.790056  u 0.361  (its rule's psi term 0.323, the rest 0.0384)", stored)
    assert not _lines_close("  guard gA (each part reproduces its stored output): E_L1 True, E_L2 False, E_L3 True "
                            "-> FAIL", stored)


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
def test_rule_reproduces_stored_output(monkeypatch):
    import he_el
    monkeypatch.setattr(he_el, "lines_in", _lines_close)          # gA to the machine's noise (run 41; docstring above)
    buf = io.StringIO()
    with redirect_stdout(buf):
        res = he_el.main()
    assert _lines_close(buf.getvalue(), _text("he_el_output.txt"))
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
