#!/usr/bin/env python3
"""W5 stage D10 part 5, step 0: which sources of each block of E_SE carry a 1/eps pole (NOTES 35d).

    python helium/w5/d10_pole_map.py      # writes d10_pole_map.json and d10_pole_map_output.txt (seconds)

Why. NOTES 35d designs a second regularization R2 (d = 3 throughout; a photon mass in the high-energy vertex, a
momentum cutoff K on the low-energy tails, the soft region from the nonrelativistic theory with the same massive
photon). R2 changes a block's finite constant term by term only where a source of that block carries a 1/eps pole
(an ultraviolet pole of a low-energy tail, through I_eps or ln Lambda_eps, or an infrared pole of a high-energy row,
through F1' or chi). A block whose sources carry no pole is the same at d = 3 in both schemes, by construction. This
step lists, for every block of E_SE^A and E_SE^B, every source with its 1/eps coefficient and its eps^0 part, so that
the later steps know which blocks need R2 and which do not.

How. Nothing is derived here and no printed value is read. d7_sum.py (stage D7 part 3, the assembly of E_SE from our
own committed pieces) is imported and run unchanged, with two changes made from outside:
  * a recorder on its Blocks.add, which keeps (part, block, source, value) for every addition;
  * its folder HERE pointed at a temporary folder that holds links to the committed input files (not to
    d7_sum.json, so the committed output cannot be overwritten). d7_sum.py writes its d7_sum.json there.
Guards: (1) that d7_sum.json equals the committed one, byte for byte, so the recorder changed nothing; (2) for every
block, the sum of the recorded 1/eps coefficients equals d7_sum.json's pole of that block (before chi is fixed).
Two blocks of d7_sum.py are intermediate: "dEV" (split into the four pi Z delta(r1) rows with the factors 1, -1, 1,
-1/2) and "Y" and "s1s2 Y" (moved by the two-photon identity into N1.F and pi q, with the factors 1/4 and
(1/2) g q^(-2 eps)). They are listed with their own sources, and the final rows they feed carry the combined source
names that d7_sum.py gives them ("dEV: ...", "identity on Y (...)").

Units and symbols as in d7_sum.json: E_SE^A rows are (1/pi) x operator, E_SE^B rows alpha^7 x kernel; chi =
chi0 + chi_m1/eps (chi_m1 = -1/3 by the cancellation, D7); lnLambda_eps = 1/eps + L - 2 ln(lambda).
"""

import contextlib
import io
import json
import os
import pathlib
import sys
import tempfile

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT_JSON = HERE / "d10_pole_map.json"
OUT_TXT = HERE / "d10_pole_map_output.txt"
INTERMEDIATE = {"dEV": "split into the four pi Z delta(r1) rows (factors 1, -1, 1, -1/2)",
                "Y": "moved by the two-photon identity into N1.F (1/4) and piq ((1/2) g q^(-2 eps))",
                "s1s2 Y": "moved by the two-photon identity into s1s2 N1.F (1/4) and s1s2 piq ((1/2) g q^(-2 eps))"}


def run_d7_with_recorder():
    """Run d7_sum.main() unchanged in a temporary folder; return (records, d7 JSON text, parts)."""
    import d7_sum

    records, instances = [], []
    orig_init, orig_add = d7_sum.Blocks.__init__, d7_sum.Blocks.add

    def rec_init(self):
        orig_init(self)
        instances.append(self)

    def rec_add(self, block, value, source):
        records.append((self, block, source, sp.expand(value)))
        orig_add(self, block, value, source)

    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        for f in HERE.glob("*.json"):
            if f.name != "d7_sum.json":
                os.symlink(f, tmp / f.name)
        saved_here = d7_sum.HERE
        d7_sum.Blocks.__init__, d7_sum.Blocks.add = rec_init, rec_add
        d7_sum.HERE = tmp
        d7_sum.CHECKS.clear()
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                d7_sum.main()
        finally:
            d7_sum.Blocks.__init__, d7_sum.Blocks.add = orig_init, orig_add
            d7_sum.HERE = saved_here
        text = (tmp / "d7_sum.json").read_text()
    if len(instances) != 2:
        raise RuntimeError(f"expected d7_sum.main() to make two Blocks (A, B), found {len(instances)}")
    part = {id(instances[0]): "A", id(instances[1]): "B"}
    out = [(part[id(obj)], blk, src, val) for obj, blk, src, val in records]
    return out, text, d7_sum.EPS


def main():
    records, d7_text, EPS = run_d7_with_recorder()
    committed = (HERE / "d7_sum.json").read_text()
    checks = {"1_d7_sum_json_reproduced_exactly": d7_text == committed}
    d7 = json.loads(committed)
    # per block and source: pole and eps^0 part
    table = {}
    for part, blk, src, val in records:
        key = f"{part}: {blk}"
        row = table.setdefault(key, {"part": part, "block": blk, "intermediate": INTERMEDIATE.get(blk),
                                     "sources": []})
        row["sources"].append({"source": src, "pole": str(sp.expand(val.coeff(EPS, -1))),
                               "finite": str(sp.expand(val.coeff(EPS, 0))),
                               "double_pole": str(sp.expand(val.coeff(EPS, -2)))})
    # guard 2: per final block, the recorded poles add up to d7's pole before chi is fixed
    mism = {}
    for key, row in table.items():
        if row["intermediate"]:
            continue
        tot = sp.expand(sum(sp.sympify(s["pole"]) for s in row["sources"]))
        ref = sp.sympify(d7["poles_by_block_before_chi"][key], locals={"chi_m1": sp.Symbol("chi_m1")})
        if sp.expand(tot - ref) != 0:
            mism[key] = (str(tot), str(ref))
    checks["2_poles_add_up_to_d7"] = not mism and set(k for k, r in table.items() if not r["intermediate"]) == set(
        d7["poles_by_block_before_chi"])
    checks["3_no_double_pole_in_any_source"] = all(s["double_pole"] == "0" for r in table.values()
                                                  for s in r["sources"])
    # the map. A final row fed by an intermediate block (a source named "dEV: ..." or "identity on Y (...)") inherits
    # the poles of that block's own sources: the combined addition is pole-free when its parts' poles cancel.
    needs, skip = [], []
    for key, row in table.items():
        with_pole = [s["source"] for s in row["sources"] if s["pole"] != "0"]
        if not row["intermediate"]:
            for s in row["sources"]:
                via = None
                if s["source"].startswith("dEV: "):
                    via = "A: dEV"
                elif s["source"].startswith("identity on Y"):
                    via = "B: s1s2 Y" if row["block"].startswith("s1s2 ") else "B: Y"
                if via is not None:
                    with_pole += [f"{x['source']} (via {via.split(': ')[1]})" for x in table[via]["sources"]
                                  if x["pole"] != "0"]
        row["sources_with_pole"] = with_pole
        if row["intermediate"]:
            continue
        (needs if with_pole else skip).append(key)
    # the summed group "H_1, H_4, H_7+H_8, H_14, H_15, H_16": d7_sum.py adds its rows as one kernel, so look at each
    # member's own stored coefficients (d6_e1_e16.json, d6_e14.json) for poles that might cancel inside the group
    import d7_sum
    members = {}
    rows16 = json.loads((HERE / "d6_e1_e16.json").read_text())["H_alpha2"]
    for name in ("E1", "E4", "E7+E8", "E15", "E16"):
        poles = {k: str(sp.expand(d7_sum.laurent(v["exact"]).coeff(EPS, -1))) for k, v in rows16[name].items()}
        members[name] = {k: p for k, p in poles.items() if p != "0"}
    h14 = json.loads((HERE / "d6_e14.json").read_text())["H14_over_q2"]
    members["E14"] = {f"{part}: {k}": str(sp.expand(d7_sum.laurent(v).coeff(EPS, -1)))
                      for part, tab in h14.items() for k, v in tab.items()}
    members["E14"] = {k: p for k, p in members["E14"].items() if p != "0"}
    checks["4_group_members_read"] = set(members) == {"E1", "E4", "E7+E8", "E14", "E15", "E16"}
    lines = ["W5 stage D10 part 5, step 0: the 1/eps poles of E_SE per block and per source (from d7_sum.py run "
             "unchanged with a recorder; our own committed pieces only; no printed value)",
             "checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items())]
    lines.append("members of the summed high-energy group, poles on their own invariants (empty = none): " +
                 "; ".join(f"{n}: {m if m else 'none'}" for n, m in members.items()))
    if mism:
        lines.append(f"  pole mismatches: {mism}")
    for key, row in table.items():
        tag = f"  [intermediate: {row['intermediate']}]" if row["intermediate"] else ""
        lines.append(f"{key}{tag}")
        for s in row["sources"]:
            lines.append(f"    {s['source']}: 1/eps ({s['pole']}); eps^0 {s['finite']}")
    lines.append("blocks with a pole in at least one source (R2 changes their parts term by term; the later steps "
                 "of 35d): " + "; ".join(needs))
    lines.append("blocks with no pole in any source (the same at d = 3 in both schemes; skipped): " + "; ".join(skip))
    res = {"stage": "W5 D10 part 5 step 0: poles per block and source (NOTES 35d)",
           "units": d7["units"], "checks": checks, "all_checks_pass": all(checks.values()),
           "pole_mismatches": mism, "group_member_poles": members, "blocks": table, "blocks_needing_R2": needs,
           "blocks_without_pole": skip}
    OUT_JSON.write_text(json.dumps(res, indent=1) + "\n")
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if not all(checks.values()):
        sys.exit(1)


if __name__ == "__main__":
    main()
