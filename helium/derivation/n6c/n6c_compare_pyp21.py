#!/usr/bin/env python3
"""Task N6c run 3: PYP21 Table 4 read by the checker, against the project's transcription and the checker's own values.

(1) My transcription (n6c_pyp21_table4.json, read from arXiv:2103.01037v2's LaTeX source) against the project's
    transcription helium/targets/reference_values.yaml (rows 'Table 4 (oprsQ1)'): exact string agreement.
(2) My computed values against the printed ones, within half a unit of the last printed digit plus the change of my
    value from Omega = 8 to 10 (the variational part of the uncertainty):
      Q1 = <4 pi delta^3(r1)> (exact moment of H3's states, n6c_lowenergy_D3.json);
      Q8 = <r^-2>, Q10 = <r^-4> (n6c_lowenergy_D3.json, my half-space quadrature);
      Q11 = <r1^-2> = 4 pi int n(r) dr (n6c_lowenergy_D3.json, the density used for D3's nuclear part);
      Q9 = -4 x pair-pair piece, Q19 = nuclear-pair pieces (nearer + farther), Q20 = -2 x nuclear-nuclear piece
           (n6c_alpha6_A.json, run 2);
      Q23 = <p1 r^-2 p1> (n6c_alpha6_T.json, run 2).
Usage: python3 helium/derivation/n6c/n6c_compare_pyp21.py   (instant; reads committed JSON files only)
Outputs: n6c_compare_pyp21_output.txt, n6c_compare_pyp21.json. Exploratory (D-010).
"""

import json
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


mine = json.loads((HERE / "n6c_pyp21_table4.json").read_text())["rows"]

# ---- (1) against the project's transcription (line-based parse of the YAML list)
text = (ROOT / "helium" / "targets" / "reference_values.yaml").read_text()
blocks = re.split(r"\n\s*- key:", text)
proj = {}
for b in blocks:
    if "Table 4 (oprsQ1)" not in b or "2103.01037" not in b:
        continue
    m_q = re.search(r"location:\s*\"Table 4 \(oprsQ1\), row '\$Q_\{?(\w+?)\}?\s*\$", b)
    m_s = re.search(r"\n\s*state:\s*\"([^\"]+)\"", b)
    m_v = re.search(r"\n\s*value:\s*\"([^\"]+)\"", b)
    if m_q and m_s and m_v:
        proj[(f"Q{m_q.group(1)}", m_s.group(1))] = m_v.group(1)
say(f"(1) my transcription of PYP21 Table 4 against helium/targets/reference_values.yaml ({len(proj)} Table-4 rows there)")
rows1 = []
for q, row in mine.items():
    for stt in ("2^3S", "2^3P"):
        p = proj.get((q, stt))
        ok = p is not None and p.replace(" ", "") == row[stt]
        rows1.append({"row": q, "state": stt, "mine": row[stt], "project": p, "agree": bool(ok)})
        say(f"  {q:4s} {stt}: mine {row[stt]:>10s}, project {str(p):>10s}  {'agree' if ok else 'DIFFER'}")

# ---- (2) computed against printed
A = json.loads((HERE / "n6c_alpha6_A.json").read_text())
T = json.loads((HERE / "n6c_alpha6_T.json").read_text())
D = json.loads((HERE / "n6c_lowenergy_D3.json").read_text())


def comp(stt, om):
    a = A[f"{stt}_Omega{om}"]["parts"]
    d = D[f"{stt}_Omega{om}"]
    return {"Q1": d["Q1"], "Q8": d["NQ12"]["r12m2"], "Q10": d["NQ12"]["r12m4"], "Q11": d["NQ12"]["Q11"],
            "Q9": -4 * a[3],
            "Q19": a[1] + a[2], "Q20": -2 * a[0], "Q23": T[f"{stt}_Omega{om}"]["Q23"]}


say("")
say("(2) my computed values (Omega = 10; Omega = 8 in brackets) against the printed ones; tolerance = 0.5e-6"
    " (half the last digit; 0.5e-6 also for Q1) + |Omega 8 - 10|")
rows2 = []
for stt in ("2^3S", "2^3P"):
    c10, c8 = comp(stt, 10), comp(stt, 8)
    for q in mine:
        printed = float(mine[q][stt])
        tol = 0.5e-6 + abs(c10[q] - c8[q])
        diff = c10[q] - printed
        ok = abs(diff) <= tol
        rows2.append({"row": q, "state": stt, "printed": printed, "mine_Omega10": c10[q], "mine_Omega8": c8[q],
                      "diff": diff, "tol": tol, "agree": bool(ok)})
        say(f"  {q:4s} {stt}: printed {printed:.6f}, mine {c10[q]:.9f} ({c8[q]:.9f}); diff {diff:+.2e},"
            f" tol {tol:.2e}  {'agree' if ok else 'DIFFER'}")
n1 = sum(r["agree"] for r in rows1)
n2 = sum(r["agree"] for r in rows2)
say("")
say(f"summary: transcription {n1} of {len(rows1)} rows agree with the project's; computed {n2} of {len(rows2)} rows"
    " agree with the printed values")
(HERE / "n6c_compare_pyp21.json").write_text(json.dumps({"transcription": rows1, "computed": rows2}, indent=1))
(HERE / "n6c_compare_pyp21_output.txt").write_text("\n".join(OUT) + "\n")
