"""W3 run 7: tests of the options added to the 3D and 3P families for E_L3 (el3_pl3.d_family, el2_pl2.family_basis)
and of the exactly known one-electron case behind helium/w3/el3_estimator_test.py. No helium value is formed or
compared here."""
import json
import math
import pathlib
import sys

import flint
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))


def _ladder():
    import el2_pl2
    return ["5"] + el2_pl2.LADDER + ["10240", "20480"]


def _key(e):
    kind, f = e
    return (kind, f.a, f.b, f.c, str(f.alpha), str(f.beta))


def test_d_family_options_add_what_they_say():
    """The defaults are run 6's family (its sizes); --bulk44 adds the (4, 4) sets of kinds '11' and '12' and nothing
    else; --xrungs keeps the other channels on the lowest rungs only; the third spectator adds one pair per rung."""
    import de_states as de
    import el3_pl3
    L = _ladder()
    base = el3_pl3.d_family(4, L)
    assert len(base) == 417 and len(el3_pl3.d_family(7, L)) == 984 and len(el3_pl3.d_family(4, L, xchannel=True)) == 1041
    b = el3_pl3.d_family(4, L, bulk44=4)
    seen = {_key(e) for e in base}
    extra = [e for e in b if _key(e) not in seen]
    assert len(b) == 465 and len({_key(e) for e in b}) == len(b)
    assert len(extra) == len(de.de_set(4, "4", "4", "11")) + len(de.de_set(4, "4", "4", "12")) == 48
    assert all(str(f.alpha) == "4" and str(f.beta) == "4" for _, f in extra)
    x4 = el3_pl3.d_family(4, L, bulk44=4, xchannel=True, xrungs=4)
    xall = el3_pl3.d_family(4, L, bulk44=4, xchannel=True)
    assert len(x4) == 657 and len(xall) == 1089
    assert {_key(e) for e in b} < {_key(e) for e in x4} < {_key(e) for e in xall}
    steepest = max(max(float(f.alpha.p) / float(f.alpha.q), float(f.beta.p) / float(f.beta.q))
                   for e in x4 if _key(e) not in {_key(y) for y in b} for f in [e[1]])
    assert steepest == 40.0                                     # the rungs 5, 10, 20, 40
    assert len(el3_pl3.d_family(4, L, bulk44=4, xchannel=True, xrungs=len(L))) == 1089
    s4 = el3_pl3.d_family(5, L, bulk44=5, spectators=("4/5", "5/2", "4"))
    assert len(s4) == 870 and len(el3_pl3.d_family(5, L, bulk44=5)) == 662
    assert len(el3_pl3.d_family(7, L, rung_omega=5, bulk44=6)) == 894


def test_p_family_bulk44():
    import el2_pl2
    from pstate import pstate_set
    L = _ladder()
    p, pb = el2_pl2.family_basis(5, L), el2_pl2.family_basis(5, L, bulk44=5)
    assert len(p) == 528 and len(pb) == 584 == len(p) + len(pstate_set(5, "4", "4"))
    assert sum(str(f.alpha) == "4" and str(f.beta) == "4" for f in pb) == 56
    assert not any(str(f.alpha) == "4" and str(f.beta) == "4" for f in p)


def test_scaled_ion_is_hydrogen_at_lambda_4():
    """The exactly known case of el3_estimator_test.py: lam = 4/Z'^2. At lam = 4 (Z' = 1) the scaled He+ response,
    its constants and its E_L3 must be hydrogen's, which run 1 computed directly (hydrogen_el.py at Z = 1)."""
    import el3_estimator_test as et
    import el3_tail
    import hydrogen_el as hyd
    lam = 4.0
    h2 = el3_tail.hydrogen_constants()
    c1 = hyd.constants(1)[3]
    h1 = {k: float(v) for k, v in c1.items()}
    assert lam**-2 * h2["A"] == pytest.approx(h1["A"], rel=1e-12)
    assert lam**-2.5 * h2["B"] == pytest.approx(h1["B"], rel=1e-12)
    assert lam**-3 * h2["C"] == pytest.approx(h1["C"], rel=1e-12)
    assert lam**-3 * (h2["D"] + h2["C"] * math.log(lam)) == pytest.approx(h1["D"], rel=1e-12)
    e1 = float(json.loads((W3 / "hydrogen_el_Z1.json").read_text())["parts"]["E_L3"]["value"])
    assert et.exact_e(lam) == pytest.approx(e1, abs=1e-9)
    old = flint.ctx.prec
    flint.ctx.prec = 192
    try:
        for k in (0.5, 7.0, 300.0):
            ka = flint.arb(k)
            g, f = (flint.arb(int(c1[n].p)) / int(c1[n].q) for n in ("G", "F"))
            direct = float((hyd.kP(1, ka, 3) - g * ka * ka - f * ka).mid())
            assert lam**-2 * el3_tail._kpt_h(lam * k) == pytest.approx(direct, rel=1e-10)
    finally:
        flint.ctx.prec = old


def test_estimator_table_supports_the_notes():
    """The stored table of el3_estimator_test.py: on the exactly known case the estimator (form L on grid M) is
    within 0.005 of the exact value for every lam, and the spread of the four variants is at least its error."""
    text = (W3 / "el3_estimator_test.txt").read_text().splitlines()
    rows = [ln for ln in text if "est (L on M) - exact" in ln]
    assert len(rows) == 4
    for ln in rows:
        spread = float(ln.split("spread of the four variants")[1].split(";")[0])
        err = float(ln.split("est (L on M) - exact =")[1].split(";")[0])
        assert abs(err) <= 0.005 and spread >= abs(err)
