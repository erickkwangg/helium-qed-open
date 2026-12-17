"""R3c (blind checker), run 19: the m alpha^5 recoil row of helium, He(2³S) minus He⁺(1s), per unit m/M, formed as NOTES.md 8l
fixes (YP10 = arXiv:1001.0406v2, eq. labels `E51`, `E511`, the next display, `Q`, `rcube`; triplet; L = ln alpha^-2):

    E^(5,1) = E_1 + E_2 + E_3 = A1 + B1 L,
    E_1 = -3 E5inf + (4Z/3) D,   E5inf = (4Z/3)(19/30 + L - ln k0) D - (7/(6 pi)) R3,
    E_2 = Z^2 [L/3 + 62/9 - (8/3) ln k0] D - (7 Z^2/(6 pi)) A,
    E_3 = (4Z/3)(19/30 + L - ln k0) dD - (7/(6 pi)) dR3 - (4Z/3) D lkM;
    He⁺(1s): D = Z^3/pi, A = -4 Z^3 ln(2Z), ln k0 = ln k0(1s; 1) + 2 ln Z, R3 = dD = dR3 = lkM = 0.

Inputs: A, dD, dR3 from rule MR5-2 (out/m5r_rule2.json; MR5-1 gave no value, NOTES.md 8n, 8o); D = Q1/(2 pi) (run 1,
results_m6.json), R3 = <r^-3> at S(16) with the u of m5_row.py, ln k0 from rule LK-2 (out/lk_rule2.json); lkM from rule LK-M2
(out/lkm_rule2.json, NOTES.md 8ac; rule LK-M1 gave no value, 8y). Without every input, no row. u is added linearly over the inputs (|partial derivative| times u).
Every number is an estimate. It reads no published value of the row and no lead value.

Run from the repository root:  python helium/checks/r3c/m5r_row.py   (-> out/m5r_row.json)
"""
import json
import os

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
mp.mp.dps = 30
Z = 2
LNK0_1S_H = mp.mpf("2.98412856")     # JM05, arXiv:quant-ph/0504002v1, table, n = 1, l = 0 (as m5_row.py)
U_LNK0_1S_H = mp.mpf("5e-9")


def parts(Zv, D, A, R3, dD, dR3, lk, lkM):
    """(A1, B1) of E^(5,1) = A1 + B1 L for one atom or ion, from the formulas above."""
    Zv, D, A, R3, dD, dR3, lk, lkM = (mp.mpf(v) for v in (Zv, D, A, R3, dD, dR3, lk, lkM))
    c = 4 * Zv / 3
    e5A = c * (mp.mpf(19) / 30 - lk) * D - 7 / (6 * mp.pi) * R3
    e5B = c * D
    A1 = (-3 * e5A + c * D + Zv ** 2 * (mp.mpf(62) / 9 - mp.mpf(8) / 3 * lk) * D - 7 * Zv ** 2 / (6 * mp.pi) * A
          + c * (mp.mpf(19) / 30 - lk) * dD - 7 / (6 * mp.pi) * dR3 - c * D * lkM)
    B1 = -3 * e5B + Zv ** 2 * D / 3 + c * dD
    return A1, B1


def ion(Zv=Z, lnk0_h=LNK0_1S_H):
    Zv = mp.mpf(Zv)
    return parts(Zv, Zv ** 3 / mp.pi, -4 * Zv ** 3 * mp.log(2 * Zv), 0, 0, 0, lnk0_h + 2 * mp.log(Zv), 0)


def row(inp, u):
    """inp, u: dicts over D, A, R3, dD, dR3, lk, lkM (2³S) and lk_h (ln k0(1s; 1)). Returns A1, B1, u_A1, u_B1, details."""
    he = parts(Z, *(inp[k] for k in ("D", "A", "R3", "dD", "dR3", "lk", "lkM")))
    io = ion(Z, inp.get("lk_h", LNK0_1S_H))
    A1, B1 = he[0] - io[0], he[1] - io[1]
    uA, uB, contrib = mp.mpf(0), mp.mpf(0), {}
    keys = ("D", "A", "R3", "dD", "dR3", "lk", "lkM")
    for k in keys:
        h = mp.mpf("1e-10") * max(1, abs(mp.mpf(inp[k])))
        up = dict(inp)
        dn = dict(inp)
        up[k] = mp.mpf(inp[k]) + h
        dn[k] = mp.mpf(inp[k]) - h
        pu = parts(Z, *(up[q] for q in keys))
        pd = parts(Z, *(dn[q] for q in keys))
        cA = abs((pu[0] - pd[0]) / (2 * h)) * mp.mpf(u[k])
        cB = abs((pu[1] - pd[1]) / (2 * h)) * mp.mpf(u[k])
        uA += cA
        uB += cB
        contrib[k] = (cA, cB)
    cH = abs(mp.mpf(Z) ** 2 * mp.mpf(8) / 3 * Z ** 3 / mp.pi - 3 * 4 * mp.mpf(Z) / 3 * Z ** 3 / mp.pi) * U_LNK0_1S_H
    uA += cH
    contrib["lk_h"] = (cH, 0)
    return A1, B1, uA, uB, {"He": he, "HeII": io, "u_contrib": contrib}


def main():
    need = {"m5r_rule2.json": "A, dD, dR3 (rule MR5-2)", "lk_rule2.json": "ln k0 (rule LK-2)",
            "lkm_rule2.json": "ln(k0)_M (rule LK-M2)"}
    missing = [f"{k}: {v}" for k, v in need.items() if not os.path.exists(os.path.join(OUT, k))]
    if missing:
        print({"row": None, "missing": missing})
        return None
    with open(os.path.join(OUT, "m5r_rule2.json")) as fh:
        mr = json.load(fh)
    with open(os.path.join(OUT, "lk_rule2.json")) as fh:
        lk = json.load(fh)
    with open(os.path.join(OUT, "lkm_rule2.json")) as fh:
        lm = json.load(fh)
    with open(os.path.join(OUT, "m5_row.json")) as fh:
        m5 = json.load(fh)
    with open(os.path.join(HERE, "results_m6.json")) as fh:
        q1 = json.load(fh)["Q1 = <4 pi delta(r1)>"]
    if mr["outcome"] != "value" or lk.get("V") is None or lm.get("V") is None:
        print({"row": None, "why": "an input rule gave no value"})
        return None
    inp = {"D": mp.mpf(q1["value"]) / (2 * mp.pi), "A": mr["values"]["A"], "R3": m5["inputs"]["r^-3"],
           "dD": mr["values"]["dD"], "dR3": mr["values"]["dR3"], "lk": lk["V"], "lkM": lm["V"]}
    u = {"D": mp.mpf(q1["u"]) / (2 * mp.pi), "A": mr["u"]["A"], "R3": m5["inputs"]["u_r^-3"], "dD": mr["u"]["dD"],
         "dR3": mr["u"]["dR3"], "lk": lk["u"], "lkM": lm["u"]}
    A1, B1, uA, uB, det = row(inp, u)
    nf = lambda x: mp.nstr(x, 12)  # noqa: E731
    out = {"A1": nf(A1), "u_A1": nf(uA), "B1": nf(B1), "u_B1": nf(uB),
           "He": [nf(v) for v in det["He"]], "HeII": [nf(v) for v in det["HeII"]],
           "u_contrib": {k: [nf(a), nf(b)] for k, (a, b) in det["u_contrib"].items()},
           "inputs": {k: str(v) for k, v in inp.items()},
           "how": "E^(5,1) = A1 + B1 ln(alpha^-2), m alpha^5 per unit m/M, He(2³S) minus He⁺(1s) (NOTES.md 8l); an estimate"}
    with open(os.path.join(OUT, "m5r_row.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
