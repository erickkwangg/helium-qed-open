"""R3c (blind checker), run 34: the m alpha^6 recoil row of 2³S as a whole (NOTES.md 8cf, pushed before it was formed).

PYP16 = arXiv:1610.04060v1, section "Final formula": E_recoil = E_i + ... + E_vii (eq. labels `Ei`, `Eii`, `Eiii`, `Eiv`, `Ev`,
`Evi`, `Evii`), the alpha^6 m^2/M correction. The row is He(2³S) minus He⁺(1s), in units of m alpha^6 per unit m/M (PYP21's
sixth table, column (m/M)^1, as NOTES.md 8c item 5 and 8af plan it; the same sign convention as my m alpha^5 recoil row, 8ae).

The atom's seven parts, from my own rules' output files (each must carry a value):
  E_i    rule EI-4             out/ei_rule4.json   (V, u; outcome "value")
  E_ii   rules EB-2, DX-4, XBC-3  out/eii_eiii.json  (E_ii)
  E_iii  rules EC-2, DX-1, XBC-2  out/eii_eiii.json  (E_iii)
  E_iv   rules ED-2, DD-3      out/eiv.json        (E_iv)
  E_v    rule EV-2             out/ev_rule2.json   (V, u; outcome "value")
  E_vi   rule EVI-3            out/evi_rule3.json  (value, u; every guard true)
  E_vii  8ag                   out/e7_row.json     (E_vii(2³S), u)
The He⁺(1s) parts:
  E_i + ... + E_vi together: Z^6 D31(n = 1) = 0, PYP16's hydrogen limit (appendix, eq. label `D31`), taken from the paper's
    derivation and checked against the Dirac formula in SymPy (derive_ion6.py, NOTES.md 8aq). The paper does not split the ion's
    sum among the six parts, so no part of the six has an ion value of its own here; only their sum (zero) enters the row.
  E_vii: computed exactly (e7_row.py, NOTES.md 8ah), equal to the m/M-linear part of CODATA 2006's hydrogen terms.
u: the seven parts' u added linearly (an upper bound for any correlation among them). An estimate. Also written, labelled and not
a value: the row with c8 and c9 of H8, H9 as printed (8ah's alternative, a factor pi smaller; NOTES.md 7a).
Reads no published or lead value.

Run from the repository root:  python helium/checks/r3c/m6r_row.py   (-> out/m6r_row.json)
"""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, "out")

import derive_ion6  # noqa: E402

PARTS = ("E_i", "E_ii", "E_iii", "E_iv", "E_v", "E_vi", "E_vii")


def ion_sum_i_to_vi(Z=2, c=None):
    """He⁺(1s) part of E_i + ... + E_vi: Z^6 D31(n = 1) (exact; zero for D31 as printed). c: D31's coefficients (controls)."""
    d = derive_ion6.d31(1) if c is None else derive_ion6.d31(1, c)
    return sp.nsimplify(sp.Integer(Z) ** 6 * d)


def form(atom, ion_vii, ion_i_vi=0):
    """atom: {part: (value, u)} for the seven parts; ion_vii: E_vii(He⁺ 1s); ion_i_vi: He⁺ part of E_i + ... + E_vi.
    Returns the row He(2³S) minus He⁺(1s), its u (linear), the sums and each part's share of u."""
    missing = [p for p in PARTS if p not in atom or atom[p][0] is None or atom[p][1] is None]
    if missing:
        raise ValueError(f"parts without a value: {missing}")
    v16 = sum(atom[p][0] for p in PARTS[:6])
    u16 = sum(atom[p][1] for p in PARTS[:6])
    row7 = atom["E_vii"][0] - ion_vii
    row = (v16 - float(ion_i_vi)) + row7
    u = u16 + atom["E_vii"][1]
    return {"row He(2³S) - He⁺(1s)": row, "u": u,
            "E_i + ... + E_vi (atom)": v16, "u_i_vi": u16, "He⁺(1s) part of E_i + ... + E_vi": float(ion_i_vi),
            "E_vii row": row7, "u_vii": atom["E_vii"][1], "E_vii(He⁺ 1s)": ion_vii,
            "parts (atom)": {p: {"value": atom[p][0], "u": atom[p][1], "share of u": atom[p][1] / u} for p in PARTS}}


def _read(name, outdir):
    with open(os.path.join(outdir, name)) as fh:
        return json.load(fh)


def load(outdir=OUT):
    """The atom's parts and the ion's E_vii (and the printed-c8, c9 alternative) from my rules' output files."""
    ei = _read("ei_rule4.json", outdir)
    if ei.get("outcome") != "value":
        raise ValueError("rule EI-4 gives no value")
    ev = _read("ev_rule2.json", outdir)
    if ev.get("outcome") != "value":
        raise ValueError("rule EV-2 gives no value")
    evi = _read("evi_rule3.json", outdir)
    if not all(evi["guards"].values()):
        raise ValueError("rule EVI-3 has a failing guard")
    e23 = _read("eii_eiii.json", outdir)
    e4 = _read("eiv.json", outdir)
    e7 = _read("e7_row.json", outdir)
    f = float           # e7_row.json stores its numbers as decimal strings
    atom = {"E_i": (f(ei["V"]), f(ei["u"])), "E_ii": (f(e23["E_ii"]["value"]), f(e23["E_ii"]["u"])),
            "E_iii": (f(e23["E_iii"]["value"]), f(e23["E_iii"]["u"])), "E_iv": (f(e4["E_iv"]["value"]), f(e4["E_iv"]["u"])),
            "E_v": (f(ev["V"]), f(ev["u"])), "E_vi": (f(evi["value"]), f(evi["u"])),
            "E_vii": (f(e7["value"]["E_vii(2³S)"]), f(e7["value"]["u"]))}
    alt = e7["alternative_printed_c8_c9_not_a_value"]
    return atom, f(e7["value"]["E_vii(He⁺ 1s)"]), (f(alt["E_vii(2³S)"]), f(alt["u"]), f(alt["E_vii(He⁺ 1s)"]))


def main():
    atom, ion7, alt = load()
    ion16 = ion_sum_i_to_vi()
    res = form(atom, ion7, ion16)
    # 8ag's check: the E_vii row equals e7_row.json's own row
    e7 = _read("e7_row.json", OUT)
    assert abs(res["E_vii row"] - float(e7["value"]["row He(2³S) - He⁺(1s)"])) <= 1e-9
    alt_atom = dict(atom, E_vii=(alt[0], alt[1]))
    res_alt = form(alt_atom, alt[2], ion16)
    out = {"what": "m alpha^6 recoil row of 2³S, He(2³S) minus He⁺(1s), PYP16's E_i + ... + E_vii (NOTES.md 8cf), units m alpha^6 "
                   "per unit m/M; estimates",
           "He⁺(1s) part of E_i + ... + E_vi, exact": str(ion16),
           **res,
           "alternative_printed_c8_c9_not_a_value": {"row He(2³S) - He⁺(1s)": res_alt["row He(2³S) - He⁺(1s)"],
                                                     "u": res_alt["u"]}}
    with open(os.path.join(OUT, "m6r_row.json"), "w") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
