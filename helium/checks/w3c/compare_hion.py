"""W3c run 4: the He+(1S) test, by script. Rule HI-E's E_L(He+, 1S) against PYP21 Table 5's row E_L^(7), column He+(1S).

Written and pushed with rule HI-E (hion_el.py), before its value existed and before the reference row was read. No
helium number and no number of the lead's is used. Under PREREGISTRATION.md section 2: U = u(ours) + u(reference),
agree if |ours - reference| <= U, disagree if it exceeds 3U, otherwise in between.

Ours: hion_el_output.txt, the line "E_L(He+, 1S) = ... u = ..." (rule HI-E). An estimate.
Reference: PYP21 = V. Patkos, V. A. Yerokhin, K. Pachucki, "Complete alpha^7 m Lamb shift of helium triplet states",
Phys. Rev. A 103, 042809 (2021), DOI 10.1103/PhysRevA.103.042809, arXiv:2103.01037v2: Table 5 (`tab:ma7`), row
E_L^(7), column He+(1S), units alpha^7 m. Read from helium/targets/reference_values.yaml (task S3's transcription, claim
T-002) and from reference_values_check.yaml (task S4's blind re-transcription); the script requires the two to agree
exactly (value and uncertainty as decimals, as helium/targets/compare_transcriptions.py does) and reads no other row.
u(reference): the transcribed uncertainty if one was printed; otherwise half a unit in the last printed digit, the
rounding bound, since then none is stated.

Diagnostic lines, no verdict: JCP05's beta's and L for 1S (jcp05_values.py, W3c run 2's typing, not yet checked
against a second typing) over pi, carried to Z = 2 by rule HI-E's law, part by part:
E_Li(2) = 64 [beta/pi + p_i (2 c_i ln^2 2 - 2 d_i ln 2)] with p_i = 2/3pi, 4/3pi, 2/3pi. They differ from ours by 64
times the Z = 1 differences of compare_hyd_output.txt (and, for E_L2, by rule H-E2's direct Z = 2 row against the
law). So if PYP21's row disagreed with ours and with these lines alike, the cause would lie in what the row contains,
not in our integrals.

Run:  python helium/checks/w3c/compare_hion.py      (prints the table; compare_hion_output.txt stores it)
"""
import os
import re
import sys
from decimal import Decimal

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
TARGETS = os.path.normpath(os.path.join(HERE, "..", "..", "targets"))
sys.path.insert(0, HERE)
sys.path.insert(1, TARGETS)

import compare_transcriptions as ct  # noqa: E402
import hion_el  # noqa: E402
import jcp05_values as j  # noqa: E402

LOCATION = "Table 5 (tab:ma7), row '$E_L^{(7)}$', column 'He+(1S)'"
JCP_KEYS = {"E_L1": "beta1", "E_L2": "beta3", "E_L3": "beta2"}


def ours(fname="hion_el_output.txt"):
    """{part: (value, u)} from rule HI-E's stored output; the key "E_L" holds the total. None if missing."""
    path = os.path.join(HERE, fname)
    if not os.path.exists(path):
        return None
    got = {}
    for line in open(path, encoding="utf-8"):
        m = re.search(r"(E_L[123]?)\(He\+, 1S\) = (\S+)\s+u = (\S+)", line)
        if m:
            got[m.group(1)] = (mp.mpf(m.group(2)), mp.mpf(m.group(3)))
    return got if "E_L" in got else None


def reference():
    """(printed, value, u_ref, how) of the one row, after requiring the two transcriptions to agree."""
    import json
    lead = [r for r in ct.read_lead(ct.LEAD) if r.get("key") == "PYP21" and r.get("location") == LOCATION]
    if len(lead) != 1:
        raise SystemExit(f"{len(lead)} lead records at {LOCATION!r}; nothing compared")
    r = lead[0]
    if r.get("state") != "He+(1S)" or r.get("unit") != "alpha^7 m":
        raise SystemExit("the lead record is not the He+(1S) row in alpha^7 m; nothing compared")
    k = ct.lead_key(r)
    check = [e for e in json.loads(ct.CHECK.read_text())["entries"] if ct.check_key(e) == k]
    if len(check) != 1:
        raise SystemExit(f"{len(check)} checker records for this row; nothing compared")
    e = check[0]
    if ct.dec(r["value"]) != ct.dec(e["value"]) or ct.dec(r.get("uncertainty")) != ct.dec(e["uncertainty"]):
        raise SystemExit("the two transcriptions of this row differ; nothing compared")
    v = ct.dec(r["value"])
    unc = ct.dec(r.get("uncertainty"))
    if unc is not None:
        return r.get("printed"), v, unc, "printed uncertainty"
    place = Decimal(1).scaleb(v.as_tuple().exponent)
    return r.get("printed"), v, place / 2, "none printed: half a unit in the last digit"


def verdict(d, U):
    if abs(d) <= U:
        return "agree"
    if abs(d) > 3 * U:
        return "disagree"
    return "in between"


def main():
    mp.mp.dps = 30
    o = ours()
    print("He+(1S) test (Z = 2), units alpha^7 m: rule HI-E against PYP21 Table 5 (tab:ma7), row E_L^(7), column He+(1S)")
    if o is None:
        print("   no value: hion_el_output.txt missing or without the line E_L(He+, 1S)")
        return 1
    printed, v, uref, how = reference()
    val, u = o["E_L"]
    ref = mp.mpf(str(v))
    ur = mp.mpf(str(uref))
    d = val - ref
    U = u + ur
    print(f"   reference: printed {printed!r}; value {v}; u(ref) = {uref} ({how}); "
          "S3 and S4 transcriptions agree")
    print(f"{'part':5} {'ours':>16} {'u(ours)':>9} {'reference':>16} {'u(ref)':>9} {'ours - ref':>11} {'U':>9}  verdict")
    print(f"{'E_L':5} {mp.nstr(val, 12):>16} {mp.nstr(u, 3):>9} {mp.nstr(ref, 12):>16} {mp.nstr(ur, 2):>9} "
          f"{mp.nstr(d, 3):>11} {mp.nstr(U, 3):>9}  {verdict(d, U)}   (rule HI-E; PYP21 Table 5)")
    # diagnostics: JCP05's 1S values carried to Z = 2 by the same law (no verdict)
    mp.mp.dps = hion_el.DPS
    cd = hion_el.cd_at_one()
    tot = mp.mpf(0)
    print("   diagnostic, no verdict: JCP05 Table I (n = 1) over pi, carried to Z = 2 by rule HI-E's law")
    for part, fname, sym, n in hion_el.PARTS:
        pref = mp.mpf(n) / (3 * mp.pi)
        c, dd = cd[part]
        b, _ = j.value(1, JCP_KEYS[part])
        x = 64 * (b / mp.pi + pref * (2 * c * mp.log(2) ** 2 - 2 * dd * mp.log(2)))
        tot += x
        mine = o.get(part, (None, None))[0]
        diff = "" if mine is None else f";  ours - this = {mp.nstr(mine - x, 3)}"
        print(f"     {part}: {mp.nstr(x, 12)}{diff}")
    L, _ = j.value(1, "L")
    xL = 64 * L / mp.pi + (tot - 64 * sum(j.value(1, JCP_KEYS[p])[0] for p in JCP_KEYS) / mp.pi)
    print(f"     E_L: {mp.nstr(xL, 12)} (from L; the sum of the three lines is {mp.nstr(tot, 12)});  "
          f"ours - this = {mp.nstr(val - xL, 3)};  reference - this = {mp.nstr(ref - xL, 3)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
