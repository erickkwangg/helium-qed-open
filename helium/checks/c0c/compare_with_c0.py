"""Task C0c, step 2: compare the blind re-assembly (c0c_results.json) with C0's output,
entry by entry. Run after c0c_reassemble.py:

    python helium/checks/c0c/compare_with_c0.py

Reads only helium/checks/c0/c0_reassemble_output.txt from C0 (opened after the blind work was
committed in 8e37e99). Exit code 0 only if every one of the 3 x 26 entries agrees within the
two enclosures plus an allowance for the different E0 and E^(4) inputs (see TOL_INPUTS), and
both checks give the same verdict for each entry.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
C0_OUT = ROOT / "helium" / "checks" / "c0" / "c0_reassemble_output.txt"
MINE = HERE / "c0c_results.json"

# C0 took E0 from Aznabaev et al. (2018) and E^(4) from PYP16 Table II; C0c derived both from
# PYP21 Table 6. The inputs differ by at most ~4e-9 (E^(4), 2^3P) and ~3e-10 (E0); with the
# largest coefficients that multiply them in E_SE (|8/3 E0 ln(alpha^-2/2)| / pi ~ 17) this moves
# an entry by < 1e-7. TOL_INPUTS is a generous allowance for that.
TOL_INPUTS = 1e-6

PASS_TO_SCEN = {
    "Pass 1": "S0: every formula as printed, rows once",
    "Pass 2": "S1: beta negative, 1/pi restored, rows once",
    "Pass 3": "S3: beta negative, 1/pi restored, all spin-dependent rows twice",
}
NAME = {"He-He+_MHz": "HeMinusHeplus_MHz"}
ROW_RE = re.compile(r"^\s{2}(\S+)\s+(2\^3S|2\^3P|He\+\(1S\))\s+(\S+)\s+\+/-\s+(\S+)\s+(\S+)\s+(\S+)\s+(yes|NO)\s+(yes|no)\s+(yes|no)\s*$")


def parse_c0(text: str) -> dict:
    passes, cur = {}, None
    for line in text.splitlines():
        m = re.match(r"^(Pass \d)\.", line)
        if m:
            cur = m.group(1)
            passes[cur] = {}
            continue
        if line.startswith("Table 5's own arithmetic"):
            cur = None
        m = ROW_RE.match(line)
        if m and cur:
            name, st, mid, rad, printed, diff, overlap, rnd, trunc = m.groups()
            passes[cur][(NAME.get(name, name), st)] = {
                "mid": float(mid), "rad": float(rad), "printed": printed, "overlap": overlap == "yes",
                "rounds": rnd == "yes", "trunc": trunc == "yes"}
    return passes


def grab(text: str, pattern: str) -> float:
    m = re.search(pattern, text)
    if not m:
        raise ValueError(pattern)
    return float(m.group(1))


def main() -> int:
    text = C0_OUT.read_text(encoding="utf-8")
    mine = json.loads(MINE.read_text())
    c0 = parse_c0(text)
    ok = True
    print("C0c vs C0: PYP21 Table 5 re-assembly, entry by entry")
    print(f"C0 file: {C0_OUT.relative_to(ROOT)}; C0c file: {MINE.relative_to(ROOT)}")
    print("Columns: entry | state | C0c midpoint | C0 midpoint | difference | allowed (radii + inputs) | "
          "C0c verdict | C0 overlap | same verdict")
    worst = 0.0
    for pname, sname in PASS_TO_SCEN.items():
        entries = {(e["row"], e["state"]): e for e in mine["scenarios"][sname]["entries"]}
        cp = c0[pname]
        print(f"\n{pname} (C0) vs {sname} (C0c): {len(cp)} C0 entries, {len(entries)} C0c entries")
        if set(cp) != set(entries):
            ok = False
            print("  ENTRY SETS DIFFER:", sorted(set(cp) ^ set(entries)))
        n_ok = 0
        for key in sorted(entries, key=lambda k: list(entries).index(k)):
            e, c = entries[key], cp.get(key)
            if c is None:
                continue
            diff = e["computed_mid"] - c["mid"]
            allow = e["computed_rad"] + c["rad"] + TOL_INPUTS
            same_verdict = (e["verdict"] == "match") == c["overlap"]
            fine = abs(diff) <= allow and same_verdict and e["table5"].startswith(c["printed"])
            n_ok += fine
            ok &= fine
            worst = max(worst, abs(diff))
            print(f"  {key[0]:18s} {key[1]:8s} {e['computed_mid']:18.9f} {c['mid']:18.9f} {diff:10.1e} {allow:8.1e}"
                  f"  {e['verdict']:10s} {'yes' if c['overlap'] else 'NO':3s}  {'same' if same_verdict else 'DIFFERENT'}"
                  + ("" if fine else "   <-- check"))
        print(f"  -> {n_ok} of {len(entries)} agree")
    print(f"\nLargest |C0c - C0| over all 78 compared values: {worst:.2e}")

    # Pieces and constants
    print("\nPieces (C0c reading 'rows once' for E_SE^sec, as in C0's 'Pieces' line):")
    d = mine["detail"]
    pieces = [
        ("2^3S E_exch first order", d["2^3S"]["exch1"], r"2\^3S: E_exch first order (\S+),"),
        ("2^3S E_exch^sec", d["2^3S"]["exch2"], r"2\^3S: .*?E_exch\^sec (\S+);"),
        ("2^3S E_SE first order", d["2^3S"]["se1"], r"2\^3S: .*?E_SE first order (\S+),"),
        ("2^3S E_SE^sec (rows once)", d["2^3S"]["se_si"] + d["2^3S"]["X"], r"2\^3S: .*?E_SE\^sec (\S+);"),
        ("2^3S E_VP first order", d["2^3S"]["vp1"], r"2\^3S: .*?E_VP first order (\S+),"),
        ("2^3S E_VP^sec", d["2^3S"]["vp2"], r"2\^3S: .*?E_VP\^sec (\S+)\n"),
        ("2^3P E_exch first order", d["2^3P"]["exch1"], r"2\^3P: E_exch first order (\S+),"),
        ("2^3P E_exch^sec", d["2^3P"]["exch2"], r"2\^3P: .*?E_exch\^sec (\S+);"),
        ("2^3P E_SE first order", d["2^3P"]["se1"], r"2\^3P: .*?E_SE first order (\S+),"),
        ("2^3P E_SE^sec (rows once)", d["2^3P"]["se_si"] + d["2^3P"]["X"], r"2\^3P: .*?E_SE\^sec (\S+);"),
        ("2^3P E_VP first order", d["2^3P"]["vp1"], r"2\^3P: .*?E_VP first order (\S+),"),
        ("2^3P E_VP^sec", d["2^3P"]["vp2"], r"2\^3P: .*?E_VP\^sec (\S+)\n"),
        ("He+ A60 implied (beta < 0)", mine["A60_implied"]["beta_negative"], r"leaves A60 = (\S+)"),
        ("2^3S E_SE, only Q_D rows twice", d["2^3S"]["readings"]["only Q_D rows twice (Q'_D = 2 Q_D)"],
         r"Q_D rows of Table 2 counted twice: 2\^3S E_SE = (\S+) "),
        ("2^3P E_SE, only Q_D rows twice", d["2^3P"]["readings"]["only Q_D rows twice (Q'_D = 2 Q_D)"],
         r"Q_D rows of Table 3 counted twice: 2\^3P E_SE = (\S+) "),
    ]
    for label, val, pat in pieces:
        cval = grab(text, pat)
        diff = val - cval
        fine = abs(diff) <= 1e-6
        ok &= fine
        print(f"  {label:34s} C0c {val:20.10f}  C0 {cval:20.10f}  diff {diff:9.1e}  {'ok' if fine else '<-- check'}")
    he_sum_c0 = grab(text, r"He\+: E_L \+ E_SE = (\S+) ")
    he_sum = mine["he_plus"]["E_L (beta negative)"] + mine["he_plus"]["E_SE"]
    print(f"  {'He+ E_L + E_SE (beta < 0)':34s} C0c {he_sum:20.10f}  C0 {he_sum_c0:20.10f}  diff {he_sum - he_sum_c0:9.1e}")
    ok &= abs(he_sum - he_sum_c0) <= 1e-6

    print("\nInputs that differ in origin:")
    for st in ("2^3S", "2^3P"):
        e0_c0 = grab(text, rf"E0 {re.escape(st)} = (\S+)")
        e4_c0 = grab(text, rf"E4 {re.escape(st)} = (\S+)")
        print(f"  {st}: E0 C0c (PYP21 Table 6) {mine['inputs'][st]['E0']:.12f} vs C0 (Aznabaev 2018) {e0_c0:.12f}: "
              f"diff {mine['inputs'][st]['E0'] - e0_c0:.1e}")
        print(f"  {st}: E4 C0c (PYP21 Table 6) {mine['inputs'][st]['E4']:.10f} vs C0 (PYP16 Table II) {e4_c0:.10f}: "
              f"diff {mine['inputs'][st]['E4'] - e4_c0:.1e}")
    # B50 windows (computed here after opening C0's file; a check of C0's numbers, not blind)
    print("\nB_50 values for which each printed E_rad2 entry is met by the enclosure (C0c recomputation):")
    sys.path.insert(0, str(HERE))
    import c0c_reassemble as cr  # noqa: E402
    inp = cr.Inputs(cr.read_records(cr.YAML))
    coefs = {st: cr.Z ** 2 / (2 * cr.PI ** 2) * inp.q(st, "1") for st in ("2^3S", "2^3P")}
    coefs["He+(1S)"] = cr.Z ** 5 / cr.PI ** 2
    printed = {"2^3S": "-72.471", "2^3P": "-69.096", "He+(1S)": "-69.885"}
    lo_all, hi_all = -1e9, 1e9
    for st, c in coefs.items():
        t = cr.ball(printed[st])              # printed value +- half a unit
        lo = float(((t.lower()) / c.lower()).mid())   # all quantities negative / positive coefficient
        hi = float(((t.upper()) / c.upper()).mid())
        lo, hi = min(lo, hi), max(lo, hi)
        lo_c0, hi_c0 = (float(x) for x in re.search(
            rf"{re.escape(st)}: printed \S+ needs B_50 in \[(\S+), (\S+)\]", text).groups())
        fine = abs(lo - lo_c0) < 2e-6 and abs(hi - hi_c0) < 2e-6
        ok &= fine
        lo_all, hi_all = max(lo_all, lo), min(hi_all, hi)
        print(f"  {st:8s} C0c [{lo:.6f}, {hi:.6f}]   C0 [{lo_c0:.6f}, {hi_c0:.6f}]   {'ok' if fine else '<-- check'}")
    print(f"  all three: [{lo_all:.6f}, {hi_all:.6f}]; printed B_50 = -21.55447(13), i.e. [-21.55460, -21.55434]")
    print(f"\nOVERALL: {'agree' if ok else 'DIFFERENCES FOUND'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
