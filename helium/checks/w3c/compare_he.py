"""W3c, task step 6: W3c's E_L of helium 2³S and 2³P, term by term, against the published values and against W3's
claims (run 125; NOTES.md section 142). WRITTEN AND PUSHED BEFORE IT WAS FIRST RUN.

When it was written, E_L1, E_L3 and E_L of 2³P did not exist (rules HE2P-E1, HE2P-E3 and HE2P-EL not applied), no
value it compares with had been read (the E_L rows of helium/targets/reference_values.yaml were listed by location,
state and unit only, never by value, uncertainty or printed string), and no claim of W3's had been opened. main()
refuses to run until rule HE2P-EL's printout exists (he_elp_output.txt, not synthetic), so before that it prints no
reference value. In the run that compares, LEAD is filled in first, from CLAIMS.md: for each quantity the ID of W3's
claim and the exact text in that claim's row that holds the value and its uncertainty. That is the only change allowed
before the first run, and the output prints every quote with its claim ID.

    Quantities (alpha^7 m): for s = 2³S and 2³P, E_L1(s), E_L2(s), E_L3(s) and E_L(s); and the transition's share
      E_L(2³P) - E_L(2³S) (E(2³P) - E(2³S)).
    Ours: rule HE-EL's printout he_el_output.txt (2³S's parts and total; claims P-173 to P-176) and rule HE2P-EL's
      he_elp_output.txt (2³P's parts, total and the transition's share), each value with its printed u. A part counts
      as valid if its rule's guards passed (HE-EL's or HE2P-EL's gA and gB for that part, and gC); a total or the
      transition only if all of that rule's guards passed. An invalid value is printed as exploratory and its verdicts
      count for nothing.
    References, each from both transcriptions of the targets: task S3's reference_values.yaml and task S4's blind
      reference_values_check.yaml, matched by compare_transcriptions' keys; the two must agree exactly (value and
      uncertainty as decimals), or the row is reported as unchecked and not compared. u(ref) is the transcribed
      uncertainty if one was printed, otherwise half a unit in the last printed digit (the rounding bound).
      PYP21 (arXiv:2103.01037v2, DOI 10.1103/PhysRevA.103.042809): Table 1 (tab:1), rows E_L1, E_L2, E_L3, columns
        2^3S and 2^3P; Table 5 (tab:ma7), row E_L^(7), columns 2^3S and 2^3P (alpha^7 m). PYP21's cut, theta(k - 1) at
        1 hartree, is the one W3c's rules use.
      YPP18 (arXiv:1808.00806v3): Table 1 (tab:1), rows E_L1, E_L2, E_L3, columns 2^3S and 2^3P, in the caption's
        atomic units, read as the coefficient of alpha^7 m (YPP18 drops the prefactor, NOTES.md section 2), with the
        same theta(k - 1) cut. A source's total is not formed from its parts. The transition's reference is Table 5's
        2^3P column minus its 2^3S column, u(ref) added linearly; YPP18 has no total, so none there.
    Lead (W3): LEAD[quantity] = (claim ID, quote). The quote must occur exactly once in the claim's row of CLAIMS.md
      (the row whose first cell is the ID) and read as "V with u U", "V ± U" or "V(D)", D the uncertainty in V's last
      digits (thin spaces, U+2212 minus and superscript exponents allowed), its numbers in alpha^7 m (a claim in other
      units needs a recorded change of this script before its first run). A quantity without an entry is reported as
      not given.
    Decision rule (PREREGISTRATION.md section 2), for each quantity and each of PYP21, YPP18 and W3: U = u(ours) +
      u(theirs); agree if |ours - theirs| <= U; disagree if |ours - theirs| > 3U; otherwise in between. Printed per
      row: ours, u, theirs, u, ours - theirs, U, |d|/U and the verdict; then the counts of verdicts per column. The
      script writes nothing into CLAIMS.md: moving claims and filling "Checked by" cells is the comparing run's, by
      these verdicts.

Run:  python helium/checks/w3c/compare_he.py      (once; its printout is stored as compare_he_output.txt)
"""
import json
import os
import re
import sys
from decimal import Decimal

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
TARGETS = os.path.join(ROOT, "helium", "targets")
CLAIMS = os.path.join(ROOT, "CLAIMS.md")
sys.path.insert(0, HERE)
sys.path.insert(1, TARGETS)

TERMS = ("E_L1", "E_L2", "E_L3", "E_L")
STATES = ("2^3S", "2^3P")
TRANSITION = ("E_L", "2^3P - 2^3S")
QUANTITIES = tuple((t, s) for s in STATES for t in TERMS) + (TRANSITION,)
OURS = {"2^3S": "he_el_output.txt", "2^3P": "he_elp_output.txt"}
ROW = {"E_L1": "$E_{L1}$", "E_L2": "$E_{L2}$", "E_L3": "$E_{L3}$"}


def ref_location(key, term, state):
    """The target's location string for (source, term, state), or None if that source does not print it."""
    if term in ROW:
        return f"Table 1 (tab:1), row '{ROW[term]}', column '{state}'"
    if key == "PYP21" and term == "E_L":
        return f"Table 5 (tab:ma7), row '$E_L^{{(7)}}$', column '{state}'"
    return None


# The lead's claims: {(term, state): (claim ID, quote)}. Filled in by the comparing run, before the first run.
LEAD = {}


def num(s):
    """A printed number: U+2212 minus, thin and ordinary spaces between digits, 'x 10^n' or 'e' exponents."""
    t = s.strip().replace("−", "-").replace(" ", "").replace(" ", "").replace(" ", "")
    t = t.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-"))
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)(?:(?:×|x)10\^?([+-]?\d+)|[eE]([+-]?\d+))?$", t)
    if not m:
        raise ValueError(f"not a number: {s!r}")
    exp = m.group(2) or m.group(3)
    return Decimal(m.group(1)).scaleb(int(exp)) if exp else Decimal(m.group(1))


def quote_value(q):
    """(value, u) from a quote "V with u U", "V ± U" or "V(D)"."""
    for sep in (" with u ", "±"):
        if sep in q:
            v, u = q.split(sep, 1)
            return num(v), abs(num(u))
    m = re.match(r"^\s*(.*\d)\((\d+)\)\s*$", q)
    if m:
        v = num(m.group(1))
        return v, Decimal(int(m.group(2))).scaleb(v.as_tuple().exponent)
    raise ValueError(f"no value and uncertainty in {q!r}")


def claim_row(cid, path=CLAIMS):
    rows = [line for line in open(path, encoding="utf-8") if line.startswith(f"| {cid} |")]
    if len(rows) != 1:
        raise SystemExit(f"{len(rows)} rows for claim {cid}; nothing compared")
    return rows[0]


def lead(path=CLAIMS, table=None):
    """{quantity: (value, u, claim ID, quote)} from LEAD (or table), each quote checked against its claim row."""
    out = {}
    for q, (cid, quote) in (LEAD if table is None else table).items():
        row = claim_row(cid, path)
        if row.count(quote) != 1:
            raise SystemExit(f"the quote for {q} occurs {row.count(quote)} times in claim {cid}; nothing compared")
        v, u = quote_value(quote)
        out[q] = (v, u, cid, quote)
    return out


# ------------------------------------------------------------------------------------------------------- ours

def parse_ours(text, state):
    """{quantity: (value, u, valid)} from rule HE-EL's (2³S) or HE2P-EL's (2³P) printout."""
    lines = text.split("\n")
    if not lines or lines[0].startswith("SYNTHETIC") or "SYNTHETIC" in text:
        raise SystemExit("a synthetic printout; nothing compared")
    sym = "2³S" if state == "2^3S" else "2³P"
    flag = {}
    for g in ("gA", "gB"):
        line = next((x for x in lines if x.strip().startswith(f"guard {g}")), "")
        flag[g] = {t: f"{t} True" in line for t in TERMS[:3]}
    gc = any(x.strip().startswith("guard gC") and x.rstrip().endswith("pass") for x in lines)
    all_ok = any(x.strip() == "all guards pass" for x in lines)
    out = {}
    for t in TERMS[:3]:
        m = next((re.match(rf"^\s*{t}: (\S+)\s+u (\S+)\s+\(its rule's", x) for x in lines
                  if re.match(rf"^\s*{t}: ", x)), None)
        if m:
            out[(t, state)] = (num(m.group(1)), num(m.group(2)), flag["gA"][t] and flag["gB"][t] and gc)
    m = re.search(rf"\*\*E_L\({sym}\) = (\S+) with u (\S+)\*\*", text)
    if m:
        out[("E_L", state)] = (num(m.group(1)), num(m.group(2)), all_ok)
    m = re.search(r"E_L\(2³P\) - E_L\(2³S\) = (\S+)\s+u (\S+)", text)
    if state == "2^3P" and m:
        out[TRANSITION] = (num(m.group(1)), num(m.group(2)), all_ok)
    return out


def ours():
    """W3c's values, or None for 2³P before rule HE2P-EL's printout exists."""
    out = {}
    for state, name in OURS.items():
        path = os.path.join(HERE, name)
        if not os.path.exists(path):
            return None
        got = parse_ours(open(path, encoding="utf-8").read(), state)
        need = [q for q in QUANTITIES if q[1] == state or (state == "2^3P" and q == TRANSITION)]
        if sorted(got) != sorted(need):
            raise SystemExit(f"{name}: found {sorted(got)}, need {sorted(need)}; nothing compared")
        out.update(got)
    return out


# ------------------------------------------------------------------------------------------------- references

def ref_counts(key, location):
    """How many records of (source, location) each transcription holds; no value is read into the result."""
    import compare_transcriptions as ct
    recs = [r for r in ct.read_lead(ct.LEAD) if r.get("key") == key and r.get("location") == location]
    keys = [ct.lead_key(r) for r in recs]
    n_check = sum(1 for e in json.loads(ct.CHECK.read_text())["entries"] if ct.check_key(e) in keys)
    return len(recs), n_check


def reference(key, location):
    """(printed, value, u_ref, how) of one target row, from both transcriptions agreeing exactly; or (None, why)."""
    import compare_transcriptions as ct
    recs = [r for r in ct.read_lead(ct.LEAD) if r.get("key") == key and r.get("location") == location]
    if len(recs) != 1:
        return None, f"{len(recs)} records in reference_values.yaml"
    r = recs[0]
    k = ct.lead_key(r)
    check = [e for e in json.loads(ct.CHECK.read_text())["entries"] if ct.check_key(e) == k]
    if len(check) != 1:
        return None, f"{len(check)} records in reference_values_check.yaml"
    e = check[0]
    if ct.dec(r["value"]) != ct.dec(e["value"]) or ct.dec(r.get("uncertainty")) != ct.dec(e.get("uncertainty")):
        return None, "the two transcriptions differ"
    v, unc = ct.dec(r["value"]), ct.dec(r.get("uncertainty"))
    if unc is not None:
        return (r.get("printed"), v, abs(unc), "printed"), None
    return (r.get("printed"), v, Decimal(1).scaleb(v.as_tuple().exponent) / 2, "half a unit in the last digit"), None


def references(key):
    """{quantity: (value, u, note)} for one source; missing or unchecked rows are reported with a reason instead."""
    out, missing = {}, {}
    for t, s in QUANTITIES[:-1]:
        loc = ref_location(key, t, s)
        if loc is None:
            continue
        got, why = reference(key, loc)
        if got is None:
            missing[(t, s)] = why
        else:
            out[(t, s)] = (got[1], got[2], f"{got[0]!r}, u {got[3]}")
    if key == "PYP21" and ("E_L", "2^3S") in out and ("E_L", "2^3P") in out:
        a, b = out[("E_L", "2^3P")], out[("E_L", "2^3S")]
        out[TRANSITION] = (a[0] - b[0], a[1] + b[1], "Table 5: 2^3P minus 2^3S, u added")
    return out, missing


# ----------------------------------------------------------------------------------------------------- verdicts

def verdict(d, U):
    if abs(d) <= U:
        return "agree"
    if abs(d) > 3 * U:
        return "disagree"
    return "in between"


def table(mine, theirs, label, absent="not printed by this source"):
    """Lines of one comparison table and the verdict counts (valid values only)."""
    lines = [f"  against {label}:",
             f"    {'quantity':22} {'ours':>14} {'u':>7} {'theirs':>14} {'u':>9} {'ours - theirs':>13} {'U':>7} "
             f"{'|d|/U':>6}  verdict"]
    counts = {}
    for q in QUANTITIES:
        if q not in mine:
            continue
        name = f"{q[0]}({q[1]})"
        if q not in theirs:
            lines.append(f"    {name:22} not compared: {theirs.get('_why', {}).get(q, absent)}")
            continue
        v, u, ok = mine[q]
        tv, tu, note = theirs[q][:3]
        d, U = v - Decimal(tv), u + Decimal(tu)
        vd = verdict(d, U)
        tag = "" if ok else "  (ours exploratory: not counted)"
        if ok:
            counts[vd] = counts.get(vd, 0) + 1
        ratio = mp.nstr(mp.mpf(str(abs(d))) / mp.mpf(str(U)), 3) if U else "inf"
        lines.append(f"    {name:22} {str(v):>14} {str(u):>7} {str(tv):>14} {str(tu):>9} {str(d):>13} {str(U):>7} "
                     f"{ratio:>6}  {vd}{tag}   [{note}]")
    lines.append("    verdicts: " + (", ".join(f"{k} {n}" for k, n in sorted(counts.items())) or "none"))
    return lines, counts


def main():
    mine = ours()
    if mine is None:
        print("compare_he: rule HE2P-EL's printout (he_elp_output.txt) does not exist yet; nothing compared, no "
              "reference value read")
        return 1
    out = ["W3c step 6 (compare_he.py, NOTES.md section 142): E_L of helium, W3c against PYP21, YPP18 and W3 "
           "(alpha^7 m; estimates; PREREGISTRATION.md section 2)"]
    for key in ("PYP21", "YPP18"):
        refs, missing = references(key)
        refs["_why"] = missing
        lines, _ = table(mine, refs, f"{key} (both transcriptions)")
        out += lines
    ld = lead()
    out.append("  W3's claims used: " + ("; ".join(f"{q[0]}({q[1]}) {cid}: {quote!r}" for q, (_, _, cid, quote)
                                                   in ld.items()) or "none given"))
    lines, _ = table(mine, {q: (v, u, cid) for q, (v, u, cid, _) in ld.items()}, "W3 (the lead's claims)", "not given")
    out += lines
    print("\n".join(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
