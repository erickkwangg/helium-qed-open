"""R3c (blind checker), run 35: the comparisons in MHz, under the rule of NOTES.md 8cl (pushed before this script ran on
reference or lead values).

My coefficients (from my own pushed output files) are converted to MHz with PYP21's constants (arXiv:2103.01037v2,
`hea7lamb_v2.tex`, caption of table `tab:5`), taken as exact: the same constants on both sides, so their uncertainties enter
neither u. Entry alpha^i (m/M)^k of PYP21's sixth table (its eq. labels `04`, `05`): E/h = c * alpha^(i-2) * (m/M)^k * 2 R_inf c,
since m c^2 / h = 2 R_inf c / alpha^2. Rows are He(2³S) minus He⁺(1s) (NOTES.md 8d). Compared with PYP21's sixth table
(transcription T-003, checked in S4) and with the lead's MHz rows (`helium/w2/compare_w2_output.txt`, tied to R3's claims as in
`lead_values.py`), by the rule of `compare_r3c.py`.

Run from the repository root:  python helium/checks/r3c/compare_mhz.py   (-> out/compare_mhz.json, compare_mhz.md)
"""
import json
import os
import re

import mpmath as mp
import sympy as sp

import compare_r3c as C
import lead_values as L

HERE = C.HERE
REPO = C.REPO
mp.mp.dps = 40

# PYP21 v2, caption of tab:5 (my transcription, run 35); checked against SOURCES.md (S2) by `check_constants`
CONST = {"R_inf c [Hz]": "3.2898419602508e15", "M/m": "7294.29954142", "1/alpha": "137.035999206"}
SOURCES_FORMS = {"R_inf c [Hz]": "3.289 841 960 250 8(64) × 10¹⁵ Hz", "M/m": "7294.299 541 42(24)",
                 "1/alpha": "137.035 999 206(11)"}

_LOC = "Table 6 (tab:5), row '$\\alpha^{}$' in the 2^3S block, column '(m/M)^{}'"
# (i, k) -> (lead row name in compare_w2_output.txt, my term whose blindness applies)
ENTRIES = {
    (2, 0): (None, "eps1 = <p1.p2>"),
    (2, 1): ("E^(2), (m/M)^1", "eps1 = <p1.p2>"),
    (2, 2): ("E^(2), (m/M)^2", "eps2 = eps''(0)/2"),
    (4, 0): ("E^(4), (m/M)^0", "E^(4) (spin-independent Breit-Pauli)"),
    (4, 1): ("E^(4), (m/M)^1", "E^(4,1)"),
    (5, 0): ("E^(5), (m/M)^0", "m alpha^5 row A"),
    (5, 1): ("E^(5), (m/M)^1", "m alpha^5 recoil row A1"),
    (6, 0): ("E^(6), (m/M)^0", "m alpha^6 Total"),
    (6, 1): ("E^(6), (m/M)^1", "m alpha^6 recoil row"),
}


def check_constants(sources=os.path.join(REPO, "helium", "targets", "SOURCES.md")):
    """My transcription of PYP21's constants equals S2's (SOURCES.md), digit for digit."""
    text = open(sources).read()
    for key, form in SOURCES_FORMS.items():
        if form not in text:
            raise ValueError(f"{key}: '{form}' not in SOURCES.md")
        digits = re.sub(r"\(\d+\)", "", form).replace(" ", "").replace("×10¹⁵Hz", "e15")
        if mp.mpf(digits) != mp.mpf(CONST[key]):
            raise ValueError(f"{key}: {digits} != {CONST[key]}")
    return True


def dirac_he_plus():
    """alpha^4 and alpha^6 coefficients of the Dirac energy of a hydrogen-like 1s1/2 state (units m c^2), SymPy, for Z = 2."""
    a, Z = sp.symbols("alpha Z", positive=True)
    n, kappa = 1, 1  # n = 1, j + 1/2 = 1
    delta = kappa - sp.sqrt(kappa**2 - (Z * a)**2)
    E = 1 / sp.sqrt(1 + (Z * a)**2 / (n - delta)**2)
    s = sp.series(E, a, 0, 8).removeO()
    c2, c4, c6 = (sp.simplify(s.coeff(a, p)) for p in (2, 4, 6))
    assert sp.simplify(c2 + Z**2 / 2) == 0
    return {"c4": c4.subs(Z, 2), "c6": c6.subs(Z, 2), "c4_Z": c4, "c6_Z": c6}


def conv(i, k):
    """MHz per unit coefficient of alpha^i (m/M)^k."""
    alpha = 1 / mp.mpf(CONST["1/alpha"])
    return alpha**(i - 2) * (1 / mp.mpf(CONST["M/m"]))**k * 2 * mp.mpf(CONST["R_inf c [Hz]"]) / mp.mpf(10)**6


def eps0(here=HERE):
    """The S(16) energy and u = 2 |E(S16) - E(S14)| (PREREGISTRATION.md section 2), from my run-1 files."""
    e16 = json.load(open(os.path.join(here, "out", "eq_single_16_std.json")))["E"]
    e14 = json.load(open(os.path.join(here, "out", "eq_single_14_std.json")))["E"]
    return float(e16), 2 * abs(float(e16) - float(e14))


def my_coefficients(mine, e0, u0, d4):
    """(i, k) -> (coefficient, u, how), He(2³S) minus He⁺(1s); every input from my pushed files."""
    g = lambda t: (float(mine[t]["value"]), float(mine[t]["u"]))  # noqa: E731
    e1, u1 = g("eps1 = <p1.p2>")
    e2, u2 = g("eps2 = eps''(0)/2")
    E4, uE4 = g("E^(4) (spin-independent Breit-Pauli)")
    E41, uE41 = g("E^(4,1)")
    A, uA = g("m alpha^5 row A")
    B, uB = g("m alpha^5 row B (of ln alpha^-2)")
    A1, uA1 = g("m alpha^5 recoil row A1")
    B1, uB1 = g("m alpha^5 recoil row B1 (of ln alpha^-2)")
    T6, uT6 = g("m alpha^6 Total")
    R6, uR6 = g("m alpha^6 recoil row")
    Lg = float(2 * mp.log(mp.mpf(CONST["1/alpha"])))  # ln(alpha^-2)
    return {
        (2, 0): (e0 + 2, u0, "eps0 + Z^2/2"),
        (2, 1): (e1 - e0 - 2, u1 + u0, "eps1 - eps0 - Z^2/2 (He⁺: -(Z^2/2) m/(m + M))"),
        (2, 2): (e0 - 2 * e1 + e2 + 2, u0 + 2 * u1 + u2, "eps0 - 2 eps1 + eps2 + Z^2/2"),
        (4, 0): (E4 - float(d4), uE4, "E^(4)(2³S) minus the Dirac alpha^4 term of He⁺(1s), -Z^4/8"),
        (4, 1): (E41, uE41, "E^(4,1), He⁺ part 0 (NOTES.md 8d)"),
        (5, 0): (A + B * Lg, uA + uB * Lg, "A + B ln(alpha^-2)"),
        (5, 1): (A1 + B1 * Lg, uA1 + uB1 * Lg, "A1 + B1 ln(alpha^-2)"),
        (6, 0): (T6, uT6, "the m alpha^6 Total in P06's layout (E_R1, E_R2 included)"),
        (6, 1): (R6, uR6, "the m alpha^6 recoil row (H8, H9 times pi, NOTES.md 7a)"),
    }


def tables(here=HERE):
    check_constants()
    d = dirac_he_plus()
    if d["c6"] != -4:
        raise ValueError("Dirac alpha^6 term of He⁺ is not -4 (P06's -E_Dirac(He⁺) = 4)")
    mine = C.my_rows(here)
    e0, u0 = eps0(here)
    coef = my_coefficients(mine, e0, u0, d["c4"])
    refs = C.read_refs()
    lead_t = L.parse_table()
    ledger = L.claim_rows()
    pub, lead = [], []
    for (i, k), (lead_name, bterm) in ENTRIES.items():
        c, u, how = coef[(i, k)]
        f = conv(i, k)
        v, uv = float(c * f), float(u * f)
        name = f"alpha^{i} (m/M)^{k}"
        r = refs[("PYP21", _LOC.format(i, k))]
        u_ref = float(r["uncertainty"]) if str(r.get("uncertainty", "")).strip() else None
        row = C.compare(name, v, uv, float(r["value"]), u_ref, C.half_unit(r["value"]))
        row.update({"ref_source": f"PYP21 ({r['arxiv']}) {r['location']}", "ref_printed": r["printed"], "coefficient": c,
                    "u_coefficient": u, "how": how, "MHz_per_unit": float(f), "blind": mine[bterm]["blind"]["published"]})
        pub.append(row)
        if lead_name:
            val, ul = lead_t[lead_name]
            hits, sig = L.tie(val, ledger)
            row = C.compare(name, v, uv, float(val), float(ul), C.half_unit(val))
            row.update({"ref_source": f"lead, {', '.join(sorted({h[0] for h in hits})) or 'not found in R3 claims'}",
                        "ref_printed": val, "tie_digits": sig, "lead_row": lead_name, "blind": mine[bterm]["blind"]["lead"]})
            lead.append(row)
    return pub, lead, {"eps0": e0, "u_eps0": u0, "dirac_he_plus": {k: str(v) for k, v in d.items()}}


def main():
    pub, lead, extra = tables()
    res = {"what": "R3c comparisons in MHz (NOTES.md 8cl); PYP21's constants taken as exact; estimates", "constants": CONST,
           "inputs": extra, "published": pub, "lead": lead}
    with open(os.path.join(HERE, "out", "compare_mhz.json"), "w") as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)
    with open(os.path.join(HERE, "compare_mhz.md"), "w") as fh:
        fh.write(C.markdown(pub, lead).replace("# R3c: per-term comparison (NOTES.md 8cj; made by `compare_r3c.py`)",
                                               "# R3c: comparisons in MHz (NOTES.md 8cl; made by `compare_mhz.py`)"))
    for r in pub + lead:
        print(f"{r['term']:<16} {r['ref_source'][:34]:<34} mine {r['mine']:+.6f} ({r['u_mine']:.1e}) ref {r['ref_printed']:<14} "
              f"d={r['d']:+.2e} U={r['U']:.1e} {r['verdict']:<12} h: {r.get('verdict_with_h', '-')}")


if __name__ == "__main__":
    main()
