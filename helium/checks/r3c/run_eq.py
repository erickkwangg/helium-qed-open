"""R3c (blind checker): E_Q, E^(4), E_R1, E_R2 of P06 for helium 2³S from one cached state.

Run from the repository root:
    python helium/checks/r3c/run_eq.py helium/checks/r3c/cache/2S3_single_12.json [quad]
quad = 'std' (default) or 'fine' (more points in every variable, a check of the quadrature).
Prints JSON with every expectation value, the exact checks and the assembled terms.

Assembly of E_Q (P06 eq. label `08`) for a spin-triplet S state, done here term by term; the
reading of each term is written next to it. Triplet: sigma1.sigma2 = 1, and every term with
delta^3(r) alone (not p delta^3(r) p) vanishes because Psi = 0 at r = 0. Units: m alpha^6.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ops  # noqa: E402

Z = 2.0
ZETA3 = 1.2020569031595942853997381615114499907649862923405
LN2 = math.log(2.0)


def exact_checks(state):
    """<1/r1 + 1/r2>, <1/r12>, <T> and the norm, exactly (S9 code), for the quadrature check."""
    import flint
    from solver import Primitive
    from rayleigh import build_components
    from integrals import to_fmpq
    basis = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in state["prims"]]
    comp = build_components(basis, triplet=True)
    flint.ctx.prec = 200
    x = flint.arb_mat([[flint.arb(v)] for v in state["x_str"]])
    def form(M):
        Ma = flint.arb_mat(M)
        return float((x.transpose() * Ma * x)[0, 0].mid())
    s = form(comp.S)
    return {"T": form(comp.T) / s, "V": form(comp.V) / s, "W": form(comp.W) / s}


def assemble(E, ev, d):
    """Terms of P06 eq. (08) for 2³S. ev: quadrature values; d: delta-function values."""
    Q = dict(ev)
    Q.update(d)
    E4 = -0.25 * Q["p1^4"] + Z / 4 * Q["Q1"] - 0.5 * Q["OO"]  # <H^(4)>, spin-independent part
    t = {}
    t["-E^3/2"] = -E ** 3 / 2
    # [(-E + 3/2 p2^2 + (1-2Z)/r2) (Z pi/4) delta(r1) + (1<->2)]; (Z pi/4) delta = (Z/16) 4 pi delta
    t["delta(r1) group"] = 2 * Z / 16 * (-E * Q["Q1"] + 1.5 * Q["Q4"] + (1 - 2 * Z) * Q["Q3"])
    # -(3 + s1.s2)/24 pi p delta(r) p = -(4/24)(1/4) <4 pi p delta(r) p>
    t["p delta(r) p"] = -(4 / 24) / 4 * Q["Q6p"]
    t["(E^2+2E4)/(4r)"] = (E ** 2 + 2 * E4) / 4 * Q["1/r"]
    t["-E/r^2 (31+5)/32"] = -E * 36 / 32 * Q["1/r^2"]
    t["-E/(2r)(Z/r1+Z/r2)"] = -E / 2 * Z * 2 * Q["1/(r1 r)"]
    t["E/4 (Z/r1+Z/r2)^2"] = E / 4 * Z ** 2 * 2 * (Q["1/r1^2"] + Q["1/(r1 r2)"])
    t["-1/r^2 (Z/r1+Z/r2-1/r)(23+5)/32"] = -28 / 32 * (2 * Z * Q["1/(r1 r^2)"] - Q["1/r^3"])
    t["-1/(4r)(Z/r1+Z/r2)^2"] = -Z ** 2 / 4 * 2 * (Q["1/(r1^2 r)"] + Q["1/(r1 r2 r)"])
    t["Z^2/(2 r1 r2)(E+Z/r1+Z/r2-1/r)"] = Z ** 2 / 2 * (E * Q["1/(r1 r2)"] + 2 * Z * Q["1/(r1^2 r2)"]
                                                         - Q["1/(r1 r2 r)"])
    t["-Z (r1/r1^3-r2/r2^3).r/r^3 (13+5)/64"] = -Z * 18 / 64 * 2 * Q["Q18"]
    t["Z/4 (r1/r1^3-r2/r2^3).r/r^2"] = Z / 4 * 2 * Q["Q19"]
    t["-Z^2/8 Q20"] = -Z ** 2 / 8 * Q["Q20"]
    t["[Z^2/8 p2^2/r1^2 + Z^2/8 p1/r1^2 p1 + p1/r^2 p1 (47+5)/64 + (1<->2)]"] = 2 * (
        Z ** 2 / 8 * Q["Q21"] + Z ** 2 / 8 * Q["Q22"] + 52 / 64 * Q["Q23"])
    t["1/4 p1 (Z/r1+Z/r2)(rr+d r^2)/r^3 p2"] = Z / 4 * 2 * Q["Q24"]
    t["P (3rr-d r^2)/r^5 P (-3+1)/192"] = -2 / 192 * Q["Q25"]
    t["-[Z/8 p2 ... p2 + (1<->2)]"] = -Z / 8 * 2 * Q["Q26"]
    t["-E/8 p1^2 p2^2"] = -E / 8 * Q["Q27"]
    t["-1/4 p1^2 (Z/r1+Z/r2) p2^2"] = -Z / 4 * 2 * Q["Q28"]
    t["1/4 p1xp2 /r p1xp2"] = 0.25 * Q["Q29"]
    t["1/8 Q30"] = 0.125 * Q["Q30"]
    EQ = sum(t.values())
    # radiative terms (P06, after eq. label 11); delta^3(r) terms vanish for a triplet.
    pi_delta_sum = Q["Q1"] / 2  # pi <delta(r1) + delta(r2)> = <4 pi delta(r1)>/2
    cR1 = 427 / 96 - 2 * LN2
    cR2 = -9 * ZETA3 / (4 * math.pi ** 2) - 2179 / (648 * math.pi ** 2) + 1.5 * LN2 - 10 / 27
    out = {
        "E4": E4, "EQ": EQ, "EQ_terms": t,
        "pi_delta_sum": pi_delta_sum,
        "E_R1_He": Z ** 2 * cR1 * pi_delta_sum,
        "E_R2_He": Z * cR2 * pi_delta_sum,
        # He+(1s): pi <delta^3(r)> = Z^3 (one electron), same formulas
        "E_R1_ion": Z ** 2 * cR1 * (pi_delta_sum - Z ** 3),
        "E_R2_ion": Z * cR2 * (pi_delta_sum - Z ** 3),
        "minus_E_Dirac_HeII": Z ** 6 / 16,
    }
    return out


def main():
    path = sys.argv[1]
    quad = sys.argv[2] if len(sys.argv) > 2 else "std"
    state = ops.load_state(path)
    with open(path) as fh:
        state["x_str"] = json.load(fh)["x"]
    if quad == "std":
        q = ops.rule(nR=16, nq=16, nr=32)
    elif quad == "fine":
        q = ops.rule(nR=22, nq=22, nr=44, q_levels=16)
    else:
        q = ops.rule(nR=10, nq=10, nr=20)
    ev = ops.expectation_values(state, q, chunk=8000)
    d = ops.delta_terms(state)
    ex = exact_checks(state)
    E = state["E"]
    res = assemble(E, ev, d)
    out = {
        "file": os.path.basename(path), "N": state["N"], "omega": state["omega"], "E": E,
        "quad": quad, "npoints": int(len(q[3])),
        "checks": {
            "norm_quad_over_exact": ev["norm"] / state["norm"],
            "1/r1 quad": ev["1/r1"], "1/r1 exact": ex["V"] / 2,
            "1/r quad": ev["1/r"], "1/r exact": ex["W"],
            "T quad": ev["T"], "T exact": ex["T"],
            "virial -E": -E,
        },
        "values": {k: v for k, v in ev.items() if k != "norm"},
        "delta": d,
    }
    out.update(res)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
