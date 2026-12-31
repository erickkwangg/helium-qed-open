#!/usr/bin/env python3
"""Task W5, run 60: which of a part's stored vectors and sums the machine and the chunk size change (exploratory;
not a rule, no value). Written and run after rule SP12's reading (sp12_reading_output.txt), to say where its numbers
come from; it changes no rule, reading, value, total or table.

    python helium/w5/sp12_breakdown.py          # writes sp12_breakdown.json and sp12_breakdown_output.txt

Three comparisons, all from committed files:
  - the machine alone: rule SP12's part 0 of SP11's row (chunk 1000, AMD EPYC 7763) against SP11's committed part 0
    (chunk 1000, Intel Xeon 6975P-C);
  - the chunk size alone: the same part of SP12 (chunk 1000, AMD EPYC 7763) against SP10's committed part 0 (chunk
    1500, AMD EPYC 7763). Part 0 of both rows covers the same 363,000 points (242 chunks of 1500, 363 chunks of 1000),
    so only the grouping of the points into chunks differs;
  - the chunk size and the machine together: SP11's six parts (Intel, chunk 1000) against SP10's six parts (AMD,
    chunk 1500), summed (the comparison SP11's reading made for Af and Bf only).
For each of the 13 stored basis vectors: its norm relative to the norm of Af (the "both" form's first right-hand
side, sp9_shr_p_chunk.rhs) and its norm-wise relative change; for Af and Bf the same; and for each scalar sum its
relative change. Long double for the vectors, double for the sums, as stored. Estimates.
"""

import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp6_shr_p_ld as sp6  # noqa: E402
import sp9_shr_p_chunk as sp9  # noqa: E402
import sp12_cpu_parts14 as sp12  # noqa: E402

OUT_JSON = HERE / "sp12_breakdown.json"
OUT_TXT = HERE / "sp12_breakdown_output.txt"


def norm(v):
    return float(np.sqrt(np.sum(np.asarray(v, dtype=np.longdouble) ** 2)))


def summed(parts):
    """The 13 basis vectors and the scalar sums of a list of parts, summed in the order given."""
    vec = {}
    for key in sp9.VECTOR_KEYS:
        for k in parts[0][key]:
            vec[f"{key}.{k}"] = sum(sp6.join_ld(*p[key][k]) for p in parts)
    sums = {}
    for key in sp12.SUM_KEYS:
        for k in parts[0][key]:
            sums[f"{key}.{k}"] = sum(p[key][k] for p in parts)
    return vec, sums


def breakdown(new_parts, old_parts):
    vn, sn = summed(new_parts)
    vo, so_ = summed(old_parts)
    an, bn = sp9.rhs(sp6.add_parts(new_parts))
    ao, bo = sp9.rhs(sp6.add_parts(old_parts))
    na = norm(ao)
    rows = {}
    for k in vo:
        rows[k] = {"norm_over_Af": norm(vo[k]) / na, "rel_change": norm(vn[k] - vo[k]) / norm(vo[k]),
                   "change_over_Af": norm(vn[k] - vo[k]) / na}
    for k, x, y in (("Af", an, ao), ("Bf", bn, bo)):
        rows[k] = {"norm_over_Af": norm(y) / na, "rel_change": norm(x - y) / norm(y), "change_over_Af": norm(x - y) / na}
    sums = {k: {"old": so_[k], "new": sn[k], "rel_change": (abs(sn[k] - so_[k]) / abs(so_[k]) if so_[k] else None)}
            for k in so_}
    return {"vectors": rows, "sums": sums}


def main():
    new = json.loads(sp12.part_file("sp11").read_text())
    p11 = sp12.load_committed_parts("sp11")
    p10 = sp12.load_committed_parts("sp10")
    same_points = (new["chunk_range"][1] * new["chunk"] == p10[0]["chunk_range"][1] * p10[0]["chunk"] == 363000
                   and new["chunk_range"][0] == p10[0]["chunk_range"][0] == 0)
    if not same_points:
        raise SystemExit("part 0 of the two rows does not cover the same points")
    res = {"machine_alone_part0": breakdown([new], [p11[0]]), "chunk_alone_part0": breakdown([new], [p10[0]]),
           "chunk_and_machine_rows": breakdown(p11, p10)}
    lines = ["W5 run 60: sp12_breakdown.py (exploratory, after rule SP12's reading; not a rule, no value): which stored "
             "vectors and sums the machine and the chunk size change; estimates; no printed number here", ""]
    names = {"machine_alone_part0": "the machine alone: part 0 of SP11's row, AMD EPYC 7763 (SP12) against Intel "
                                    "Xeon 6975P-C (SP11), chunk 1000",
             "chunk_alone_part0": "the chunk size alone: part 0, the same 363,000 points, chunk 1000 (SP12) against "
                                  "chunk 1500 (SP10), both AMD EPYC 7763",
             "chunk_and_machine_rows": "chunk and machine together: SP11's six parts (Intel, chunk 1000) against "
                                       "SP10's six parts (AMD, chunk 1500)"}
    for key, title in names.items():
        r = res[key]
        lines.append(title)
        lines.append("  vector         |v|/|Af|     |dv|/|v|    |dv|/|Af|")
        for k, v in sorted(r["vectors"].items(), key=lambda kv: -kv[1]["change_over_Af"]):
            lines.append(f"  {k:<14s} {v['norm_over_Af']:.3e}  {v['rel_change']:.3e}  {v['change_over_Af']:.3e}")
        big = sorted(((k, s) for k, s in r["sums"].items() if s["rel_change"] is not None),
                     key=lambda kv: -kv[1]["rel_change"])
        lines.append("  scalar sums, largest relative changes: " + ", ".join(
            f"{k} {s['rel_change']:.2e} (value {s['old']:.3e})" for k, s in big[:6]))
        lines.append("  scalar sums, smallest relative changes: " + ", ".join(
            f"{k} {s['rel_change']:.2e} (value {s['old']:.3e})" for k, s in big[-4:]))
        lines.append("")
    OUT_JSON.write_text(json.dumps(res, indent=1) + "\n")
    OUT_TXT.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
