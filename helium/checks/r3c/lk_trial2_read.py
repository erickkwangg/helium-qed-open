"""R3c (blind checker), run 15: read trial LK-T2 (NOTES.md 6f) from out/lk_T1*_K*.json: for each point the part
without tail, ln 2 + (D ln K0 - int_0^K0 f)/D, and ln k0 with the tail models M2, M3, M4. Writes
out/lk_T2_summary.json. A diagnostic, no value."""
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def main():
    summary = {}
    files = sorted(glob.glob(os.path.join(OUT, "lk_T1*_K*.json")))
    files += [os.path.join(OUT, f"lk_T1_psi8_om{om}_p320_n48.json") for om in (4, 5, 6)]
    for path in files:
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            d = json.load(fh)
        D = float(d["D"])
        name = os.path.basename(path)[:-5]
        rec = {"N": d["N"], "label": d["label"], "omega": d["omega"], "nodes": d.get("nodes")}
        for K in [k for k in d if k.startswith("K")]:
            K0 = float(K[1:])
            base = math.log(2) + (D * math.log(K0) - float(d[K]["low"])) / D
            vals = {m: float(d[K][m]["lnk0"]) for m in ("M2", "M3", "M4")}
            rec[K] = {"no_tail": base, **vals, "M3_minus_M4": vals["M3"] - vals["M4"]}
        summary[name] = rec
        print(name, json.dumps(rec))
    with open(os.path.join(OUT, "lk_T2_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)


if __name__ == "__main__":
    main()
