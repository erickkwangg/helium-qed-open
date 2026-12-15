#!/usr/bin/env python3
"""Task R3 (W2), run 2: helium 2^3S Bethe-logarithm runs with product rungs, and their values
after the hydrogen-like tail correction of ladder_reference.py.

    python helium/w2/tail_corrected.py [--add RUN.json ...]   # writes tail_corrected_output.txt

--add stores run files written by run_bethe_log.py (--product-from ...) in
bethe_helium_runs.json under 'product_runs'. The table lists every stored run; for runs with a
common ladder (the same exponents for both spectator sets) whose ladder is in
ladder_reference.json it adds
    corrected = l_inf + (1 - eta) [ l_b(He) - l_b(hydrogen-like Z = 2, same ladder) ],
with l_inf from this project's own hydrogen value (hydrogen_1s.json) + ln 4.
Everything here is an **estimate** and **convergence data**: no helium value is claimed by this
script. D_ref is Z*Q1 of the S state used (Q1 from first_order_23S.json at the same Omega_S).
"""

import argparse
import json
import pathlib
import sys

import mpmath

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ladder_reference import corrected  # noqa: E402

RUNS = HERE / "bethe_helium_runs.json"
KEYS = ("steps", "ratio", "omega_sec", "omega_bulk", "omega_s", "prec", "product_from", "amax", "bmax", "cmax",
        "common_ladder")
LABEL = ("helium 2^3S runs with product rungs (run 2): convergence data, NOT a result; each row is reproduced by "
         "run_bethe_log.py --case helium --solver lanczos with its parameters")


def add_runs(paths):
    data = json.loads(RUNS.read_text())
    rows = data.setdefault("product_runs", [])
    data["product_label"] = LABEL
    for path in paths:
        r = json.loads(pathlib.Path(path).read_text())
        r.setdefault("common_ladder", None)          # the first runs predate the option
        key = tuple(r.get(k) for k in KEYS)
        if not any(tuple(x.get(k) for k in KEYS) == key for x in rows):
            rows.append(r)
    rows.sort(key=lambda r: (r["common_ladder"] is None, r["omega_s"], r["omega_bulk"], r["amax"], r["bmax"],
                             r["cmax"], r["product_from"], r["steps"]))
    RUNS.write_text(json.dumps(data, indent=1) + "\n")


def own_hydrogen():
    """This project's hydrogen-like ln k0(1s): the six-power long ladders if present, else run 1's."""
    long = HERE / "hydrogen_1s_long.json"
    return json.loads((long if long.exists() else HERE / "hydrogen_1s.json").read_text())


def corrected_runs():
    """[(run, corrected value as mpf)] for the stored common-ladder runs that have a reference row."""
    mpmath.mp.dps = 40
    data = json.loads(RUNS.read_text())
    ref = {(r["steps"], r["powers"], r["alpha0"]): r
           for r in json.loads((HERE / "ladder_reference.json").read_text())["rows"]}
    l_inf = own_hydrogen()["values"]["lnk0_1s"]
    out = []
    for r in data.get("product_runs", []):
        key = (r["steps"], r["amax"] + 1, r["common_ladder"])
        if r["common_ladder"] is not None and r["product_from"] == 0 and key in ref and r["ratio"] == 2:
            out.append((r, corrected(r["lnk0"], ref[key], l_inf)[0]))
    return out


def q1_of(omega_s):
    first = json.loads((HERE / "first_order_23S.json").read_text())
    for r in first["runs"]:
        if r["omega"] == omega_s:
            return mpmath.mpf(r["Q1"])
    return None


def table():
    mpmath.mp.dps = 40
    data = json.loads(RUNS.read_text())
    ref = {(r["steps"], r["powers"], r["alpha0"]): r
           for r in json.loads((HERE / "ladder_reference.json").read_text())["rows"]}
    own = own_hydrogen()
    l_inf = own["values"]["lnk0_1s"]
    lines = ["Helium 2^3S Bethe logarithm, product rungs (estimates; convergence data, NOT a result)",
             f"hydrogen value used for the tail correction: ln k0(1s) = {l_inf} (own, u = {own['u']['lnk0_1s']})",
             "ladder  rungs  a<=  b<=  c<=  from  O_bulk  O_S   N_P   ln k0 (basis)     D/(Z Q1) - 1   correction     ln k0 (corrected)"]
    out_rows = []
    for r in data.get("product_runs", []):
        q1 = q1_of(r["omega_s"])
        drel = mpmath.mpf(r["D"]) / (2 * q1) - 1 if q1 is not None else mpmath.nan
        key = (r["steps"], r["amax"] + 1, r["common_ladder"])
        if r["common_ladder"] is not None and r["product_from"] == 0 and key in ref and r["ratio"] == 2:
            value, corr = corrected(r["lnk0"], ref[key], l_inf)
            tail = f"{float(corr):+.6e}   {mpmath.nstr(value, 13)}"
        else:
            value, tail = None, "-              -"
        ladder = r["common_ladder"] or "2, 1/2"
        lines.append(f"{ladder:6s}  {r['steps']:3d}    {r['amax']}    {r['bmax']}    {r['cmax']}    {r['product_from']:2d}     "
                     f"{r['omega_bulk']}      {r['omega_s']:2d}  {r['n_p']:5d}   {mpmath.nstr(mpmath.mpf(r['lnk0']), 13)}   "
                     f"{float(drel):+.3e}   {tail}")
        out_rows.append((r, value))
    text = "\n".join(lines) + "\n"
    (HERE / "tail_corrected_output.txt").write_text(text)
    print(text, end="")
    return out_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--add", nargs="*", default=[])
    args = ap.parse_args()
    if args.add:
        add_runs(args.add)
    table()


if __name__ == "__main__":
    main()
