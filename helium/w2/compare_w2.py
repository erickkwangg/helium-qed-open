#!/usr/bin/env python3
"""Task R3 (W2): compare this project's 2^3S values with the published ones (claim T-003) under
the rule of PREREGISTRATION.md section 2.

    python helium/w2/compare_w2.py            # writes helium/w2/compare_w2_output.txt

Rule, per term: U = u(ours) + u(reference); agree if |ours - reference| <= U, disagree if > 3U,
otherwise "in between". u(reference) is the printed uncertainty; where the source prints none it
is taken as half a unit of the last printed digit (the same convention as
helium/approaches/A3_hb_analysis_plan.md section 5). This script only reads committed result
files; rows whose inputs do not exist yet are listed as "not computed yet".
"""

import json
import pathlib
import re
import sys
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
TARGETS = HERE.parents[0] / "targets" / "reference_values.yaml"


def load_targets():
    """Records of reference_values.yaml as dicts (the file is flat 'key: "value"' YAML)."""
    records = []
    for block in TARGETS.read_text().split("\n  - key: ")[1:]:
        rec = {}
        for line in ("key: " + block).splitlines():
            m = re.match(r'\s*(\w+): "(.*)"\s*$', line)
            if m:
                rec[m.group(1)] = m.group(2).replace("\\\\", "\\")
        records.append(rec)
    return records


def find(records, key, location_part, state="2^3S"):
    hits = [r for r in records if r["key"] == key and location_part in r["location"] and r["state"] == state]
    if len(hits) != 1:
        raise LookupError(f"{key} / {location_part}: {len(hits)} records")
    return hits[0]


def reference_uncertainty(rec):
    """Printed uncertainty, or half a unit of the last printed digit."""
    if rec["uncertainty"]:
        return Decimal(rec["uncertainty"]), "printed"
    digits = -Decimal(rec["value"]).as_tuple().exponent
    return Decimal(5) / Decimal(10) ** (digits + 1), "half last digit"


def verdict(ours, u_ours, ref, u_ref):
    diff = abs(ours - ref)
    U = u_ours + u_ref
    if diff <= U:
        return "agree"
    if diff > 3 * U:
        return "disagree"
    return "in between"


ROWS = [
    # (label, unit, reference key, location part, our file, our key)
    ("ln k0", "", "K19", "row '2', column 'n^3S'", "bethe_log_23S.json", "lnk0"),
    ("E^(5), (m/M)^0", "MHz", "PYP21", "row '$\\alpha^5$' in the 2^3S block, column '(m/M)^0'", "e5_23S.json", "E5_MHz"),
    ("E^(4), (m/M)^0", "MHz", "PYP21", "row '$\\alpha^4$' in the 2^3S block, column '(m/M)^0'", "eq_23S.json", "E4_ion_MHz"),
    ("E_Q", "alpha^6 m", "P06", "row '$E_Q$'", "eq_23S.json", "E_Q"),
    ("E'_A", "alpha^6 m", "P06", "row '$E'_A$'", None, "EA_prime"),      # the file: e6_total_23S.ea_prime_source()
    ("E_B", "alpha^6 m", "P06", "row '$E_B$'", "spin_second_order_23S.json", "E_B"),
    ("E_C", "alpha^6 m", "P06", "row '$E_C$'", "spin_second_order_23S.json", "E_C"),
    ("E_D", "alpha^6 m", "P06", "row '$E_D$'", "ed_23S.json", "E_D"),
    ("E^(6) subtotal", "alpha^6 m", "P06", "row 'Subtotal'", "e6_total_23S.json", "E6_subtotal"),
    ("E_R1", "alpha^6 m", "P06", "row '$E_{R1}$'", "first_order_23S.json", "E_R1"),
    ("E_R2", "alpha^6 m", "P06", "row '$E_{R2}$'", "first_order_23S.json", "E_R2"),
    ("E^(6) total", "alpha^6 m", "P06", "row 'Total'", "e6_total_23S.json", "E6_total"),
    ("E^(6), (m/M)^0", "MHz", "PYP21", "row '$\\alpha^6$' in the 2^3S block, column '(m/M)^0'", "e6_total_23S.json", "E6_MHz"),
    # run 12: the recoil rows. The nonrelativistic m/M series is a by-product of the state perturbed
    # by the nuclear kinetic energy (recoil_e5.py). The m alpha^5 recoil row has a value since run 13
    # (recoil_y.py: c0 + c1 y with this project's own y). The m alpha^6 recoil row has none: its file
    # does not exist, so it is listed as "not computed yet"
    ("E^(2), (m/M)^1", "MHz", "PYP21", "row '$\\alpha^2$' in the 2^3S block, column '(m/M)^1'", "recoil_e5_23S.json", "E21_MHz"),
    ("E^(2), (m/M)^2", "MHz", "PYP21", "row '$\\alpha^2$' in the 2^3S block, column '(m/M)^2'", "recoil_e5_23S.json", "E22_MHz"),
    ("E^(2), (m/M)^3", "MHz", "PYP21", "row '$\\alpha^2$' in the 2^3S block, column '(m/M)^3'", "recoil_e5_23S.json", "E23_MHz"),
    # run 16: the m alpha^4 recoil row, a by-product of E_vi: delta_M E^(4) of recoil_e6_vi.py in MHz
    # (the same quantity of He+(1s) is exactly zero). Added after that script's rule; see its docstring
    ("E^(4), (m/M)^1", "MHz", "PYP21", "row '$\\alpha^4$' in the 2^3S block, column '(m/M)^1'", "e6_recoil_vi_23S.json", "E41_MHz"),
    ("E^(5), (m/M)^1", "MHz", "PYP21", "row '$\\alpha^5$' in the 2^3S block, column '(m/M)^1'", "e5_recoil_23S.json", "E51_MHz"),
    ("E^(6), (m/M)^1", "MHz", "PYP21", "row '$\\alpha^6$' in the 2^3S block, column '(m/M)^1'", "e6_recoil_23S.json", "E61_MHz"),
    # run 13: E_vii, the contact part of the m alpha^6 recoil correction (one of the seven parts of
    # PYP16's Table 3; recoil_e6_vii.py), with the operators as PYP16 prints them. The row above it
    # stays without a value: E_i to E_vi are not computed
    ("E_vii of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{vii}$'", "e6_recoil_vii_23S.json", "E_vii"),
    # run 15: E_v, the part of the same correction that holds the perturbed wave function in first
    # order (27 terms; recoil_e6_v.py). It is the atom's own E_v, as PYP16's Table 3 lists it. Two of
    # the seven parts have a value now; the row 'E^(6), (m/M)^1' still has none
    ("E_v of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{v}$'", "e6_recoil_v_23S.json", "E_v"),
    # run 16: E_vi, the first-order terms of the same correction in the unperturbed state (35
    # expectation values; recoil_e6_vi.py). It cancels 98 % of E_v. Three of the seven parts have a
    # value now; the row 'E^(6), (m/M)^1' still has none
    ("E_vi of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{vi}$'", "e6_recoil_vi_23S.json", "E_vi"),
    # run 17: E_iv, the third-order terms with H_D of the same correction: the first-order change of
    # run 7's second-order sum E_D under P^2/2 (recoil_e6_iv.py; -5 E_D from the stretching, and the
    # mass-polarization part by differences). Four of the seven parts have a value; the row
    # 'E^(6), (m/M)^1' still has none
    ("E_iv of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{iv}$'", "e6_recoil_iv_23S.json", "E_iv"),
    # run 18: E_ii and E_iii, the second- and third-order terms with H_B and H_C of the same correction
    # (recoil_e6_ii_iii.py; NOTES.md 24): -5 E_B and -5 E_C from the stretching, the mass-polarization
    # parts by differences, and the cross sums with the recoil terms of H_B and H_C as PYP16 prints them
    # (its eq. labels `49`, `50`). Six of the seven parts have a value; the row 'E^(6), (m/M)^1' still
    # has none. For E_iii the rule's word is 'disagree': that is the arithmetic of the rule and NOT a
    # confirmed disagreement (see the footer this script prints, and NOTES.md 24e)
    ("E_ii of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{ii}$'", "e6_recoil_ii_iii_23S.json", "E_ii"),
    ("E_iii of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{iii}$'", "e6_recoil_ii_iii_23S.json", "E_iii"),
    # run 20: E_i, the last of the seven parts: the first-order change of E'_A's second-order sum when the
    # nucleus moves (recoil_e6_i_cross.py, recoil_e6_i_value.py; NOTES.md 26): -E'_A from the stretching,
    # the mass-polarization part by differences, and a cross sum with PYP16's operator of eq. label `62`.
    # The value is the outcome of rule 2 of recoil_e6_i_value.py (the first rule gave none). All seven
    # parts have a value now; the row 'E^(6), (m/M)^1' itself is still not formed
    ("E_i of E^(6,1)", "alpha^6 m^2/M", "PYP16", "row '$E_\\textrm{i}$'", "e6_recoil_i_23S.json", "E_i"),
]


# run 8: the sum with one term taken out stays in the table as a cross-check once the sum with two
# terms gives the project's E'_A row (docstring of ea_prime_ee_23S.py); it enters no total.
# run 9: three E'_A values exist (one, two and three terms taken out of the second-order sum). The
# one that e6_total_23S.ea_prime_source() names is the row "E'_A"; the others follow it as cross-checks
CROSS_CHECKS = [("E'_A, 3 terms", "alpha^6 m", "P06", "row '$E'_A$'", "ea_prime_third_23S.json", "EA_prime"),
                ("E'_A, two terms", "alpha^6 m", "P06", "row '$E'_A$'", "ea_prime_ee_23S.json", "EA_prime"),
                ("E'_A, one term", "alpha^6 m", "P06", "row '$E'_A$'", "ea_prime_23S.json", "EA_prime")]


LONG_DOUBLE_FILE = "eq_23S_ld.json"
EI_LONG_DOUBLE_FILE = "e6_recoil_i_ld_23S.json"


def our_value(filename, key):
    if filename is None:
        import e6_total_23S
        filename = e6_total_23S.ea_prime_source()
    path = HERE / filename
    if not path.exists():
        return None
    data = json.loads(path.read_text())
    if "values" not in data:
        return None
    return Decimal(data["values"][key]), Decimal(data["u"][key])


def main():
    records = load_targets()
    lines = ["R3 (W2), helium 2^3S: comparison with published values (PREREGISTRATION.md section 2 rule)",
             "All 'ours' values are estimates; u(ours) from basis convergence. U = u(ours) + u(ref).",
             "",
             f"{'term':16s} {'ours':>24s} {'u(ours)':>10s} {'reference':>22s} {'u(ref)':>9s} {'ours-ref':>11s} {'U':>9s}  verdict"]
    import e6_total_23S
    rows = list(ROWS)
    source = e6_total_23S.ea_prime_source()
    at = [r[0] for r in rows].index("E'_A") + 1
    for cross in reversed(CROSS_CHECKS):
        if cross[4] != source and our_value(cross[4], cross[5]) is not None:
            rows.insert(at, cross)
    # run 14: two rules give a y and with it an m alpha^5 recoil row (recoil_y.py, run 13;
    # recoil_y2.py, run 14). The file that recoil_y2.e5_recoil_source() names is the project's row
    # (the criterion is in the docstring of recoil_y2.py, fixed before its runs); the other one, if
    # it has a value, follows it as a cross-check row
    import recoil_y2
    at = [r[0] for r in rows].index("E^(5), (m/M)^1")
    files = {recoil_y2.RUN13_OUT: "run 13", recoil_y2.OUT: "run 14"}
    project = recoil_y2.e5_recoil_source()
    rows[at] = rows[at][:4] + (project, rows[at][5])
    for filename, run in files.items():
        if filename != project and our_value(filename, rows[at][5]) is not None:
            rows.insert(at + 1, (f"E^(5,1), {run}",) + rows[at][1:4] + (filename, rows[at][5]))
    # R3d, item 3: eq_23S_ld.py recomputes the largest basis behind the m alpha^4 row and E_Q in long
    # double, under run 2's rule. If its rule gave a value, each gets a row of its own after run 2's
    # row. By that script's statement (pushed before any of its rows) the new row is the project's
    # value and run 2's row stays as a cross-check; run 2's rows keep their names, because R3's
    # claims and the blind checker's table (helium/checks/r3c/lead_values.py) refer to them
    for label, new_label in (("E^(4), (m/M)^0", "E^(4), R3d"), ("E_Q", "E_Q, R3d")):
        at = [r[0] for r in rows].index(label)
        if our_value(LONG_DOUBLE_FILE, rows[at][5]) is not None:
            rows.insert(at + 1, (new_label,) + rows[at][1:4] + (LONG_DOUBLE_FILE, rows[at][5]))
    # R3d, item 1: recoil_e6_i_ld.py takes E_i to one more basis (Omega = 12, vectors in long double)
    # under rule 3, pushed before any of its rows. If that rule gave a value it is the project's E_i
    # and gets a row of its own after rule 2's row, which keeps its name (R3's claims and the blind
    # checker's table refer to it)
    at = [r[0] for r in rows].index("E_i of E^(6,1)")
    if our_value(EI_LONG_DOUBLE_FILE, rows[at][5]) is not None:
        rows.insert(at + 1, ("E_i, R3d",) + rows[at][1:4] + (EI_LONG_DOUBLE_FILE, rows[at][5]))
    for label, unit, key, loc, filename, our_key in rows:
        # the K19 record is stored under state 'n^3S'
        rec = find(records, key, loc, state="n^3S" if key == "K19" else "2^3S")
        ref = Decimal(rec["value"])
        u_ref, how = reference_uncertainty(rec)
        ours = our_value(filename, our_key)
        if ours is None:
            lines.append(f"{label:16s} {'not computed yet':>24s} {'':>10s} {rec['printed']:>22s}")
            continue
        val, u = ours
        v = verdict(val, u, ref, u_ref)
        lines.append(f"{label:16s} {val:>24.15f} {u:>10.1e} {rec['printed']:>22s} {u_ref:>9.1e} {val - ref:>+11.2e} "
                     f"{u + u_ref:>9.1e}  {v}  [{unit}; u(ref): {how}; {rec['key']} {rec['location']}]")
    if any(line.split("  [")[0].rstrip().endswith(" disagree") for line in lines):
        # run 18: the first row with this word. The footer only says how to read it; it changes no verdict
        lines += ["",
                  "'disagree' in this table is the arithmetic of the rule only (|ours - reference| > 3 U). Under",
                  "PREREGISTRATION.md section 2 a disagreement needs the independent checker and the expert reviewer;",
                  "until then the row is an open question, and the error may be ours (helium/w2/NOTES.md 24e)."]
    text = "\n".join(lines) + "\n"
    (HERE / "compare_w2_output.txt").write_text(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
