#!/usr/bin/env python3
"""Task R3 (W2), run 12: a test with a known answer of how well a fixed Bethe-logarithm basis
follows a perturbed atom. Convergence data; it gives no value of anything.

    # three runs of the existing driver, kinetic energy times 1, 1 + t, 1 - t (t = 1/1000):
    python helium/w2/run_bethe_log.py --case helium <basis options> --kinetic-scale 1      --out DIR/NAME_0.json
    python helium/w2/run_bethe_log.py --case helium <basis options> --kinetic-scale 1001/1000 --out DIR/NAME_p.json
    python helium/w2/run_bethe_log.py --case helium <basis options> --kinetic-scale 999/1000  --out DIR/NAME_m.json
    python helium/w2/bethe_scaling_test.py --dir DIR --names NAME ... --out helium/w2/bethe_scaling_test.json

With H = (1 + t) T + V every length is divided by 1 + t and every energy too, so
    ln k0(t) = ln k0(0) - ln(1 + t),      E(t) = E(0)/(1 + t),      D(t) = D(0)/(1 + t)^3
exactly (D is the sum rule 2 pi Z <delta^3(r1) + delta^3(r2)>, which the P basis delivers). A basis
with fixed exponents follows this only approximately. dev(t) = ln k0(t) - ln k0(0) + ln(1 + t), and
|dev(+t) - dev(-t)|/(2t) is the error of d ln k0/dt taken in this basis (exact value: -1).

Stored rows (run 12): b3 and b3n18 are 14 and 18 rungs of the driver's default two-ladder form
(common_ladder null), run first by oversight; c14 and c18 are the same on the common ladder from 1/2,
the form of the production family (bethe_family_spark.py). NOTES.md 18h reads them.

Why: the m alpha^5 recoil row needs y, the change of ln k0 per unit of p1.p2 (recoil_e5.py). It
will be a difference of two such runs. This test says what such a difference is worth, for the one
perturbation whose answer is known. It does not say that the same holds for p1.p2.
"""

import argparse
import json
import pathlib

import mpmath

mpmath.mp.dps = 30


def collect(directory, name):
    runs = {tag: json.loads((pathlib.Path(directory) / f"{name}_{tag}.json").read_text()) for tag in ("0", "p", "m")}
    scales = {tag: mpmath.mpf(1) if tag == "0" else mpmath.mpf(int(runs[tag]["kinetic_scale"].split("/")[0]))
              / int(runs[tag]["kinetic_scale"].split("/")[1]) for tag in runs}
    t = scales["p"] - 1
    if abs(scales["m"] - (1 - t)) > mpmath.mpf(10) ** -25:
        raise ValueError("the two scaled runs are not at +t and -t")
    out = {"name": name, "t": mpmath.nstr(t, 6), "n_p": runs["0"]["n_p"], "n_s": runs["0"]["n_s"],
           "options": {k: runs["0"][k] for k in ("steps", "ratio", "omega_sec", "omega_bulk", "omega_s", "prec", "solver",
                                                 "product_from", "amax", "bmax", "cmax", "common_ladder") if k in runs["0"]},
           "lnk0": {tag: runs[tag]["lnk0"] for tag in runs}, "seconds": {tag: runs[tag]["seconds_total"] for tag in runs}}
    dev = {}
    for quantity, power in (("lnk0", None), ("E0", 1), ("D", 3)):
        base = mpmath.mpf(runs["0"][quantity])
        for tag in ("p", "m"):
            value = mpmath.mpf(runs[tag][quantity])
            if power is None:
                dev[(quantity, tag)] = value - base + mpmath.log(scales[tag])
            else:
                dev[(quantity, tag)] = value / base * scales[tag] ** power - 1
        out[f"{quantity}_deviation"] = {tag: mpmath.nstr(dev[(quantity, tag)], 6) for tag in ("p", "m")}
        out[f"{quantity}_derivative_error"] = mpmath.nstr(abs(dev[(quantity, "p")] - dev[(quantity, "m")]) / (2 * t), 4)
    out["lnk0_derivative"] = mpmath.nstr((mpmath.mpf(runs["p"]["lnk0"]) - mpmath.mpf(runs["m"]["lnk0"])) / (2 * t), 12)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    result = {"label": "helium 2^3S: the Bethe logarithm under H = (1 + t) T + V in a fixed basis; exact: "
                       "ln k0(t) = ln k0(0) - ln(1 + t). Convergence data, no value (NOTES.md 18h)",
              "rows": [collect(args.dir, name) for name in args.names]}
    pathlib.Path(args.out).write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
