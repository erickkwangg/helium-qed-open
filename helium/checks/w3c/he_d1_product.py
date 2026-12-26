"""W3c (blind checker), run 76: YPP18 appendix A's printed D1 of P_L1 on non-interacting two-electron product states
A(r1) B(r2) (A, B = 1s, 2s, 2p of one nuclear charge Z, the e-e interaction switched off), term by term and exactly, to
test (i) that the formula's terms reduce to the one-electron ones there (its cross terms between the electrons cancel),
and (ii) which reading of its p pi delta3 p term (NOTES.md section 12) holds for a P state. NOTES.md section 91. No
helium state, no value of E_L1, no QED number: every number here is an exact closed form of a one-electron problem.

Why (section 12): on 1s(r1) 2p(r2) without e-e terms P_L1(k) is exactly the one-electron P_L1 of 1s plus that of 2p
(the cross terms vanish by angular momentum and orthogonality: <a|p|a> = 0, <delta a|p a> = 0 since delta a keeps a's
l, <delta a|a> = 0, and the resolvent keeps each electron's l), so its exact D1 is D1(1s) + D1(2p), both known (section 9:
hydrogen 1s, the projected formula, met by the rows; section 90: Z^6/64 for 2p, from the expansion and the rows). Reading
(a), total L = 0 between the p's, keeps part of the 1s electron's cusp term on this state; reading (b), l1 = 0, drops
it. Which one equals D1(1s) + D1(2p) decides, provided the other terms reduce, which is the proviso tested here.

The formula (he_d1.py's transcription of YPP18 = arXiv:1808.00806v3, source lines 735 to 766, run 30), with the e-e
coupling lam made explicit (V = -Z/r1 - Z/r2 + lam/r, every r = r12 term and the e-e Breit terms times lam; lam = 1 is
he_d1.d1_parts exactly, a test):
    D1 = T1 + E4 (2 lam <1/r> - 4 E) + < (Z/2) p1 pi d3(r1) p1 + (Z/r1)(E - V)^2 - X1/2 - (1/2) p1^2 (Z/r1) p2^2
             + lam p1^i (Z/r1)(d^ij/r + r^i r^j/r^3) p2^j
             + [E - (Z + lam)/r2 + p2^2/2 + lam <1/r> + Z^2 (-7 + 9 ln 2)] pi Z d3(r1) + (1 <-> 2) >,
    T1 = -2 Z <H_A (E - H)'^-1 (K1 + K2)> = -2 Z <delta psi_A|(K1 + K2) psi>/N,  K_a = r_a/r_a^3 . grad_a,
    X1 = (Z^2/r1^2)(E - V - p2^2/2) - (1/2) p1 (Z^2/r1^2) p1,  Z^3/r1^3 regularized as appendix A says.
On A(1) B(2) at lam = 0: delta psi_A = delta A_A(1) B(2) + A(1) delta B_A(2), delta phi_A = delta phi + (Q - <Q>) phi,
Q = -Z/(4r) (hyd_pl1.py's one-electron Q; the e-e part of YPP18's Q carries lam), delta phi of 1s and 2p from
hyd_2p_pl1_tail.state (SymPy; no hand algebra), E4 = <H4> of each, H4 = -p^4/8 + (Z pi/2) delta3(r). The (1 <-> 2) term
is the same operator on B(1) A(2): he_d1.d1_parts doubles it because |psi|^2 is symmetric on 2³S; here each half is taken
on its own. Every two-electron average factorizes into one-electron ones on the product (computed below from the
orbitals, m-summed for 2p); the e-e averages enter as free symbols, so at lam = 0 the result is shown not to need them.

The p pi delta3 p term, (Z/8) <p1 . 4 pi delta3(r1) p1> per electron after the direction average, with its readings: near
r1 = 0 grad1 psi is n1 f'(0) B(r2) for an s orbital A (the cusp; n1 = r1/r1, l1 = 1) and delta_im f(0) B(r2) for
A = x_m f(r) (regular, l1 = 0). (b) l1 = 0 keeps the regular part only. (a) total L = 0 keeps the rotation-invariant part
of each component d1i psi_m: its projection on {1, n1 . n2} (the L = 0 functions with l1, l2 <= 1), by exact angular
integrals in SymPy. No projection keeps all.

Run:  python helium/checks/w3c/he_d1_product.py      (output he_d1_product_output.txt; a few seconds)
"""
import functools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import sympy as sp  # noqa: E402

import hyd_2p_pl1_tail as hp1  # noqa: E402

r = hp1.r
NAMES = ("1s", "2s", "2p")
EE_KEYS = ("rm1", "r1m1_rm1", "r1m1_rm2", "r1m2_rm1", "r1m1_r2m1_rm1", "grad1_r1m1_B_grad2")   # averages with r = r12
DOUBLED = ("(Z/r1)(E-V)^2", "-X1/2", "-p1^2 Z/r1 p2^2 / 2", "tensor", "delta bracket")


# --- the terms, as he_d1.d1_parts, with the e-e coupling lam ----------------------------------------------------------

def parts_lam(av, E4, lam, Z, ln2):
    """he_d1.d1_parts' terms without its p delta p term, with lam: (once, doubled). 'doubled' holds each term with its
    (1 <-> 2) term as he_d1 writes it for a symmetric |psi|^2, i.e. twice the electron-1 term."""
    E = av["E"]
    E4term = E4 * (2 * lam * av["rm1"] - 4 * E)
    W2 = (Z ** 2 * av["r1m3_reg"] + Z ** 2 * av["r1m1_r2m2"] + lam ** 2 * av["r1m1_rm2"] + 2 * Z ** 2 * av["r1m2_r2m1"]
          - 2 * Z * lam * av["r1m2_rm1"] - 2 * Z * lam * av["r1m1_r2m1_rm1"])
    EW = Z * av["r1m2"] + Z * av["r1m1_r2m1"] - lam * av["r1m1_rm1"]
    ZEV2 = 2 * Z * (E ** 2 * av["r1m1"] + 2 * E * EW + W2)
    X1 = Z ** 2 * (E * av["r1m2"] + Z * av["r1m3_reg"] + Z * av["r1m2_r2m1"] - lam * av["r1m2_rm1"]
                   - av["g2_r1m2"] / 2 - av["g1_r1m2"] / 2)
    doubled = {"(Z/r1)(E-V)^2": ZEV2, "-X1/2": -X1, "-p1^2 Z/r1 p2^2 / 2": -Z * av["lap1_r1m1_lap2"],
               "tensor": 2 * Z * lam * av["grad1_r1m1_B_grad2"],
               "delta bracket": 2 * (Z / 4) * ((E + lam * av["rm1"] + Z ** 2 * (-7 + 9 * ln2)) * av["d0"]
                                               - (Z + lam) * av["d1"] + av["dp"] / 2)}
    return {"E4(<2/r> - 4E)": E4term}, doubled, X1


# --- one-electron data, exact -----------------------------------------------------------------------------------------

def canon(v):
    """v expanded, with every log of an integer written as a sum of logs of primes (exact; for zero tests and print)."""
    v = sp.expand(v)
    rep = {}
    for a in v.atoms(sp.log):
        n = a.args[0]
        if n.is_Integer and n > 1:
            rep[a] = sp.Add(*[e * sp.log(sp.Integer(q)) for q, e in sp.factorint(int(n)).items()])
    return sp.expand(v.xreplace(rep))


def _int(expr, s):
    """Int_0^inf expr dr for expr = e^(-s r) sum_p (q_p + q'_p ln r) r^p (p > -1), exact."""
    tot = 0
    for (p, j), q in hp1.split(expr, s).items():
        tot += q * hp1.mom(p, s, j)
    return sp.expand(tot)


@functools.lru_cache(maxsize=None)
def orbital(name, Z):
    """Exact one-electron averages of the hydrogen-like orbital (m-summed for 2p, phi_m = x_m f), each over N.
    Radial integrals carry the measure r^2 dr; the 4 pi of the angles is put back where an absolute value needs it."""
    Zs = sp.Integer(Z)
    if name == "1s":
        beta, f, l, E = Zs, sp.exp(-Zs * r), 0, -Zs ** 2 / 2
        g = hp1.state("1s", Z)["g"]
    elif name == "2s":
        beta, f, l, E = Zs / 2, (1 - Zs * r / 2) * sp.exp(-Zs * r / 2), 0, -Zs ** 2 / 8
        g = None                                   # not needed: T1's cross terms vanish by <delta phi_A|phi> = 0
    elif name == "2p":
        beta, f, l, E = Zs / 2, sp.exp(-Zs * r / 2), 1, -Zs ** 2 / 8
        g = hp1.state("2p", Z)["g"]
    else:
        raise ValueError(name)
    s = 2 * beta
    fp, fpp = sp.diff(f, r), sp.diff(f, r, 2)
    if l == 0:
        w = f ** 2                                  # |phi|^2
        grad2 = fp ** 2                             # |grad phi|^2
        lapf = fpp + 2 * fp / r                     # lap phi / (angular factor)
        lap_phi_phi = lapf * f                      # (lap phi) phi
        lap2 = lapf ** 2                            # |lap phi|^2
        kphi = f * fp / r ** 2                      # phi K phi, K phi = f'/r^2
        phi0 = f.subs(r, 0) ** 2                    # |phi(0)|^2
    else:
        w = r ** 2 * f ** 2                         # sum_m x_m^2 f^2
        grad2 = 3 * f ** 2 + 2 * r * f * fp + r ** 2 * fp ** 2      # sum_{i,m} (delta_im f + x_i x_m f'/r)^2
        lapf = fpp + 4 * fp / r                     # lap (x_m f) = x_m (f'' + 4 f'/r)
        lap_phi_phi = r ** 2 * lapf * f
        lap2 = r ** 2 * lapf ** 2
        kphi = r ** 2 * f * (f + r * fp) / r ** 3   # sum_m x_m f . x_m (f + r f')/r^3
        phi0 = sp.Integer(0)
    n0 = _int(r ** 2 * w, s)                        # N / (4 pi)
    av = lambda h: sp.expand(_int(sp.expand(r ** 2 * h), s) / n0)    # noqa: E731
    out = {"name": name, "Z": Zs, "l": l, "E": E, "N": 4 * sp.pi * n0}
    out["inv1"], out["inv2"] = av(w / r), av(w / r ** 2)
    if l == 0:                                      # appendix A: lim_a <theta(r - a)/r^3 + 4 pi d3(r) (gamma + ln a)>
        P = sp.expand(w * sp.exp(s * r))
        P0 = P.subs(r, 0)
        out["inv3reg"] = sp.expand((_int(sp.expand((P - P0) / r) * sp.exp(-s * r), s) - P0 * sp.log(s)) / n0)
    else:
        out["inv3reg"] = av(w / r ** 3)
    out["p2"] = av(grad2)                           # <|grad phi|^2> = <p^2>
    out["lap_self"] = av(lap_phi_phi)               # <phi|lap phi> = -<p^2>
    out["g_r2"] = av(grad2 / r ** 2)                # <|grad phi|^2 / r^2>
    out["lap_r1"] = av(lap_phi_phi / r)             # <(lap phi) r^-1 phi>
    out["d0"] = sp.expand(4 * sp.pi * phi0 / out["N"])
    out["E4"] = sp.expand(-av(lap2) / 8 + Zs * sp.pi / 2 * phi0 / out["N"])
    out["K_self"] = av(kphi)                        # <phi|K phi>
    if g is not None:
        gA = sp.expand(g - Zs / (4 * r) + Zs / 4 * out["inv1"])       # delta phi_A = gA phi
        out["dA_overlap"] = av(sp.expand(gA * w))   # <delta phi_A|phi> (must be 0)
        out["dA_K"] = av(sp.expand(gA * kphi))      # <delta phi_A|K phi>
    # the p delta p term's pieces at the origin: (Z/8) <p . 4 pi delta3 p> = (Z/8) 4 pi sum |d_i phi(0)|^2 / N
    if l == 0:
        out["grad0"] = {"cusp": sp.expand(fp.subs(r, 0) ** 2), "regular": sp.Integer(0)}   # d_i phi -> n_i f'(0)
    else:
        out["grad0"] = {"cusp": sp.Integer(0), "regular": 3 * f.subs(r, 0) ** 2}          # delta_im f(0), m-summed
    return out


def one_electron(name, Z):
    """Appendix A's printed D1 reduced to one electron (no electron 2: its r2, p2 and r12 terms drop), per term,
    under the readings; the doubled terms count once."""
    o = orbital(name, Z)
    av = empty_pair(o)
    once, doubled, X1 = parts_lam(av, o["E4"], 0, o["Z"], sp.log(2))
    t = {k: sp.expand(v / 2) for k, v in doubled.items()}
    t.update(once)
    if "dA_K" in o:
        t["second order"] = sp.expand(-2 * o["Z"] * o["dA_K"])
    pdp = pdp_terms(o, None)
    return t, pdp


def empty_pair(o):
    """The averages of A(1) with no electron 2 (every r2, p2 and r12 average zero)."""
    av = {"E": o["E"], "r1m1": o["inv1"], "r1m2": o["inv2"], "r1m3_reg": o["inv3reg"], "g1_r1m2": o["g_r2"],
          "d0": o["d0"]}
    for k in ("rm1", "r1m1_r2m1", "r1m1_rm1", "r1m1_r2m2", "r1m1_rm2", "r1m2_r2m1", "r1m2_rm1", "r1m1_r2m1_rm1",
              "g2_r1m2", "lap1_r1m1_lap2", "grad1_r1m1_B_grad2", "d1", "dp"):
        av[k] = sp.Integer(0)
    return av


def product_pair(a, b, ee):
    """The averages on A(1) B(2): products of one-electron averages; e-e averages are the free symbols ee."""
    av = {"E": a["E"] + b["E"], "r1m1": a["inv1"], "r1m2": a["inv2"], "r1m3_reg": a["inv3reg"],
          "r1m1_r2m1": a["inv1"] * b["inv1"], "r1m1_r2m2": a["inv1"] * b["inv2"], "r1m2_r2m1": a["inv2"] * b["inv1"],
          "g1_r1m2": a["g_r2"], "g2_r1m2": a["inv2"] * b["p2"], "lap1_r1m1_lap2": a["lap_r1"] * b["lap_self"],
          "d0": a["d0"], "d1": a["d0"] * b["inv1"], "dp": a["d0"] * b["p2"]}
    av.update(ee)
    return av


# --- the p pi delta3 p term and its readings --------------------------------------------------------------------------

th1, ph1, th2, ph2 = sp.symbols("th1 ph1 th2 ph2", real=True)
N1 = (sp.sin(th1) * sp.cos(ph1), sp.sin(th1) * sp.sin(ph1), sp.cos(th1))
N2 = (sp.sin(th2) * sp.cos(ph2), sp.sin(th2) * sp.sin(ph2), sp.cos(th2))


def _ang(expr):
    """Int dOmega1 dOmega2 expr, exact."""
    e = sp.integrate(sp.expand(expr) * sp.sin(th1), (ph1, 0, 2 * sp.pi), (th1, 0, sp.pi))
    return sp.simplify(sp.integrate(sp.expand(e) * sp.sin(th2), (ph2, 0, 2 * sp.pi), (th2, 0, sp.pi)))


def _p0(F):
    """The total-L = 0 part of F(n1, n2) when F lies in l1, l2 <= 1: its projection on {1, n1 . n2}."""
    out = 0
    for bvec in (sp.Integer(1), sum(N1[i] * N2[i] for i in range(3))):
        out += _ang(bvec * F) / _ang(bvec * bvec) * bvec
    return sp.expand(out)


@functools.lru_cache(maxsize=None)
def l0_fraction(cusp_a, l_b):
    """The share of sum_{i,m} Int |d1i psi_m|^2 dOmega1 dOmega2 at r1 -> 0 kept by reading (a): A's gradient at the
    origin has angular part n1_i (cusp) or delta_im (regular, A = x_m f), B's part is 1 (l_b = 0) or n2_m (l_b = 1)."""
    num = den = 0
    ms = range(3) if (l_b == 1 or not cusp_a) else (None,)
    for i in range(3):
        for m in ms:
            fa = N1[i] if cusp_a else (1 if i == m else 0)
            fb = N2[m] if l_b == 1 else 1
            F = fa * fb
            if F == 0:
                continue
            den += _ang(F * F)
            P = _p0(F)
            num += _ang(P * P)
    return sp.nsimplify(num / den)


def pdp_terms(a, b):
    """(Z/8) <p1 . 4 pi delta3(r1) p1> with A at electron 1 and B (or nothing) at electron 2, by reading."""
    Z = a["Z"]
    full = {k: Z / 8 * 4 * sp.pi * v / a["N"] for k, v in a["grad0"].items()}
    unproj = sp.expand(full["cusp"] + full["regular"])
    lb = 0 if b is None else b["l"]
    qa = 0
    for kind, v in full.items():
        if v != 0:
            qa += l0_fraction(kind == "cusp", lb) * v
    return {"(a) total L = 0": sp.expand(qa), "(b) l1 = 0": sp.expand(full["regular"]), "no projection": unproj}


# --- the product state ------------------------------------------------------------------------------------------------

def ee_symbols():
    return {k: sp.Symbol("ee_" + k) for k in EE_KEYS}


def product_d1(na, nb, Z, lam=0, drop=()):
    """Appendix A's D1 on A(r1) B(r2) without e-e terms (lam = 0), term by term, with the cross terms split off.
    drop: product averages set to zero (a control: the cross terms must then fail to cancel)."""
    a, b = orbital(na, Z), orbital(nb, Z)
    ee = ee_symbols()
    ln2 = sp.log(2)
    E4 = a["E4"] + b["E4"]
    av12, av21 = product_pair(a, b, ee), product_pair(b, a, ee)
    for k in drop:
        av12[k] = av21[k] = sp.Integer(0)
    once, d12, _ = parts_lam(av12, E4, lam, a["Z"], ln2)
    _, d21, _ = parts_lam(av21, E4, lam, a["Z"], ln2)
    terms = dict(once)
    for k in DOUBLED:
        terms[k] = sp.expand((d12[k] + d21[k]) / 2)
    out = {"terms": terms}
    if "dA_K" in a and "dA_K" in b:
        cross = (a["dA_overlap"] * b["K_self"] + a["K_self"] * b["dA_overlap"])
        terms["second order"] = sp.expand(-2 * a["Z"] * (a["dA_K"] + b["dA_K"] + cross))
        out["second order cross"] = sp.expand(-2 * a["Z"] * cross)
    pa, pb = pdp_terms(a, b), pdp_terms(b, a)
    out["pdp"] = {k: sp.expand(pa[k] + pb[k]) for k in pa}
    ta, pda = one_electron(na, Z)
    tb, pdb = one_electron(nb, Z)
    out["one"] = (ta, tb)
    out["cross"] = {k: canon(v - ta.get(k, 0) - tb.get(k, 0)) for k, v in terms.items()}
    out["cross total"] = canon(sum(out["cross"].values()))
    out["pdp_cross"] = {k: canon(out["pdp"][k] - pda[k] - pdb[k]) for k in out["pdp"]}
    if "second order" in terms:
        base = sp.expand(sum(terms.values()))
        out["D1"] = {k: canon(base + v) for k, v in out["pdp"].items()}
        tgt = exact_one(na, Z) + exact_one(nb, Z)
        out["D1 - exact"] = {k: canon(v - tgt) for k, v in out["D1"].items()}
    return out


def exact_one(name, Z):
    """The one-electron D1 the rows confirm: 1s, section 9's projected formula; 2p, section 90's Z^6/64."""
    return hp1.exact_constants(name, Z)["D1"]


def main():
    print("W3c run 76: YPP18 appendix A's printed D1 on non-interacting product states (exact; NOTES.md section 91)")
    for Z in (1, 2, 3):
        print(f"\n=== Z = {Z} ===")
        for name in NAMES:
            o = orbital(name, Z)
            line = (f"{name}: E {o['E']}, E4 {o['E4']}, <1/r> {o['inv1']}, <1/r^2> {o['inv2']}, <1/r^3>_reg "
                    f"{canon(o['inv3reg'])}, <p^2> {o['p2']} (<phi|lap phi> {o['lap_self']}), "
                    f"<|grad|^2/r^2> {o['g_r2']}, <lap phi/r . phi> {o['lap_r1']}, d0 {o['d0']}, <phi|K phi> "
                    f"{o['K_self']}")
            if "dA_K" in o:
                line += f", <dphi_A|phi> {o['dA_overlap']}, <dphi_A|K phi> {canon(o['dA_K'])}"
            print(line)
        for name in ("1s", "2p"):
            t, pdp = one_electron(name, Z)
            print(f"one electron {name}: " + ", ".join(f"{k} {canon(v)}" for k, v in t.items()))
            proj = canon(sum(t.values()) + pdp["(b) l1 = 0"])
            print("   p delta p: " + ", ".join(f"{k} {v}" for k, v in pdp.items())
                  + f";  D1 (b) {proj};  exact (rows) {canon(exact_one(name, Z))};  "
                  f"difference {canon(proj - exact_one(name, Z))}")
        for na, nb in (("1s", "2p"), ("1s", "2s"), ("2s", "2p")):
            res = product_d1(na, nb, Z)
            print(f"product {na}(r1) {nb}(r2), lam = 0:")
            for k, v in res["terms"].items():
                print(f"   {k:22s} {canon(v)}   cross {res['cross'][k]}")
            print(f"   sum of the cross terms {res['cross total']}")
            if "second order cross" in res:
                print(f"   second order's cross part {res['second order cross']}")
            for k, v in res["pdp"].items():
                print(f"   p delta p {k:16s} {v}   cross {res['pdp_cross'][k]}")
            if "D1" in res:
                for k, v in res["D1"].items():
                    print(f"   D1 {k:16s} {v} = {sp.N(v, 15)}   minus [D1({na}) + D1({nb})] (exact, the rows') = "
                          f"{res['D1 - exact'][k]}")
            free = set().union(*[sp.sympify(v).free_symbols for v in res["terms"].values()])
            print(f"   free symbols left (e-e averages must drop at lam = 0): {sorted(map(str, free)) or 'none'}")
        for drop in (("g2_r1m2",), ("lap1_r1m1_lap2",), ("dp",)):
            res = product_d1("1s", "2p", Z, drop=drop)
            print(f"control on 1s(r1) 2p(r2): with {drop[0]} set to zero the cross terms sum to {res['cross total']}")


if __name__ == "__main__":
    main()
