"""R3c (blind checker), run 15: read trial LK-T1 (NOTES.md 6d) from out/lk_T1_*.json: the items (1) to (6) it is
read for. Prints a table; writes out/lk_T1_summary.json. A diagnostic, no value."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")


def load(psi, om, prec=320, nodes=48):
    name = f"lk_T1_psi{psi}_om{om}_p{prec}_n{nodes}.json"
    if psi == 8 and om == 3:
        name = "lk_T1_psi8_om3_p320.json"
    path = os.path.join(OUT, name)
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def main():
    rows = {}
    for om in (3, 4, 5, 6):
        d = load(8, om)
        if d is None:
            continue
        rows[om] = d
    summary = {"series_psi8": {}, "checks": {}}
    prev = None
    for om, d in rows.items():
        gap = float(d["p2_exact"]) - float(d["p2N"])
        rec = {"N": d["N"], "p2_gap": gap}
        for K in ("K100", "K1000"):
            vals = {m: float(d[K][m]["lnk0"]) for m in ("M2", "M3", "M4")}
            rec[K] = vals
            rec[K + "_spread"] = max(vals.values()) - min(vals.values())
            rec[K + "_c2p_per_D"] = float(d[K]["M3"]["coef"][0]) / float(d["D"])
        if prev is not None:
            rec["step_M3_K1000"] = rec["K1000"]["M3"] - prev["K1000"]["M3"]
            rec["step_M3_K100"] = rec["K100"]["M3"] - prev["K100"]["M3"]
        summary["series_psi8"][om] = rec
        prev = rec
        print(om, rec)
    base = load(8, 5)
    for tag, d in (("nodes64", load(8, 5, 320, 64)), ("prec200", load(8, 5, 200, 48)), ("psi10", load(10, 5))):
        if d is None or base is None:
            continue
        diff = {K: {m: float(d[K][m]["lnk0"]) - float(base[K][m]["lnk0"]) for m in ("M2", "M3", "M4")}
                for K in ("K100", "K1000")}
        summary["checks"][tag] = diff
        print(tag, diff)
    with open(os.path.join(OUT, "lk_T1_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)


if __name__ == "__main__":
    main()
