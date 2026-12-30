#!/usr/bin/env python3
"""W5 stage D10 part 5, step 3b: the soft regions of H_L1 and H_L2 below K at photon mass, and with step 3a the q^2
and P1.P2 blocks in R2 (NOTES 36j, 37). Internal: no printed value is read.

    python helium/w5/d10_r2_l12_soft.py      # writes d10_r2_l12_soft.json and _output.txt (under a minute)

H_L1 and H_L2 (D4 parts 1 and 1b) are the dipole-level parts of E_SE's low-energy part at relative order alpha^2:
H^(4) in the Hamiltonian and state (H_L1), and the current correction dj_a = i[H^(4), r_a] at either vertex (H_L2).
Together they are the first-order part in H^(4) of <v_a.(H - E) v_a>, with the full velocity v_a = i[H, r_a] =
p_a + dj_a and H = H0 + H^(4) (D4: E_L1 + E_L2 = J <p X p + 2 Re dj X p>, X = H - E; the wave-function term belongs to
the second-order term, as in D4). Derived here, at d = 3 with the massive Feynman-gauge photon below K:
  1. Transverse photons (k^0 in the exponentials): delta_perp^ij <v^i X v^j>/omega^2, average (2/3) <v.X v>, with
     int_0^K k^2/omega^3 dk = ln(2K/mu) - 1 (step 1's).
  2. Longitudinal + scalar photons: step 1's kernel -(mu^2/k^2) <rho^+ (X + omega)^-1 rho> holds for the full H if the
     longitudinal photon couples to a current with k.j(k) = [H, rho], rho = e^{ik.r_a}. Then rho^+ X rho = X + D1 + D2
     + ..., with D1 the O(k) part of e^{-ik.r_a} H e^{ik.r_a} - H. Checked here:
       (a) D1 = k.v_a for each spin-independent piece of H^(4) (the p^4 term, a local potential such as the Darwin
           delta terms, and a generic orbit-orbit form p_1^x f p_2^y + h.c.), pointwise on test functions; for the
           orbit-orbit form D2 = 0 (it is linear in p_1), for the p^4 term D2 is not zero;
       (b) the words of (X + D1 + D2)^3 at order k^2 that survive on an eigenstate (no X first or last): only
           D1 X D1, so D2 does not enter (enumerated with noncommuting letters);
       (c) <(k.v) X (k.v)> averages to (k^2/3) <v.X v>, the same operator as the transverse photons, with
           int_0^K mu^2 k^2/omega^5 dk = 1/3.
     So per unit <v.X v> the soft region is (2/3)(ln(2K/mu) - 1) + 1/9 = 2 S, and the d = 3 tail is
     (2/3) ln(K/Lambda) = 2 T: soft(H_L1 + H_L2) = c0 S for any block, c0 its d = 3 tail coefficient.
  3. The blocks: soft = (c0(H_L1) + c0(H_L2)) S + step 3a's E_L3 soft region, set beside run 27's required soft region
     (d10_r2_step3_targets.json); then R2's block = H_9(mu) - soft + tail + pole-free group, against D7's block.
Not covered: the charge density's own corrections (the Darwin factor 1 - k^2/8 moves every word up by k^2, so no
mu-free word of this order remains; the spin-orbit part is linear in one sigma and drops out of the centroid, as in
D4), terms of second order in H^(4), and recoil in the dipole terms (step 1's leading order).
"""

import itertools
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d10_r2_hydrogen as h1  # noqa: E402

k = sp.Symbol("k", positive=True)
K = sp.Symbol("K", positive=True)
mu = sp.Symbol("mu", positive=True)
lnmu, lnK, lnLam = sp.symbols("ln_mu ln_K ln_Lambda")


def bch_checks():
    """D1 (the O(t) term of e^{-i t k.r1} O e^{i t k.r1}) against k.(i[O, r1]) on a generic two-electron test function,
    for O = -p1^4/8, a local potential g(r1, r2), and the orbit-orbit form p1^x f p2^y + p2^y f p1^x; and the O(t^2)
    term (D2) of each."""
    co = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    r1 = co[:3]
    kk = sp.symbols("k1 k2 k3", real=True)
    t = sp.Symbol("t", real=True)
    psi = sp.Function("psi")(*co)
    f = sp.Function("f")(*co)
    g = sp.Function("g")(*co)
    p = lambda h, c: -sp.I * sp.diff(h, c)  # noqa: E731
    p1sq = lambda h: sum(p(p(h, c), c) for c in r1)  # noqa: E731
    ops = {
        "p^4 term": lambda h: -p1sq(p1sq(h)) / 8,
        "local potential (Darwin delta terms)": lambda h: g * h,
        "orbit-orbit form p1^x f p2^y + h.c.": lambda h: p(f * p(h, co[4]), co[0]) + p(f * p(h, co[0]), co[4]),
    }
    phase = sp.exp(sp.I * t * sum(a * b for a, b in zip(kk, r1)))
    out = {}
    for name, O in ops.items():
        conj = sp.expand(sp.simplify(O(phase * psi) / phase))
        d1 = sp.diff(conj, t).subs(t, 0)
        d2 = sp.diff(conj, t, 2).subs(t, 0) / 2
        comm = sum(kv * sp.I * (O(c * psi) - c * O(psi)) for kv, c in zip(kk, r1))
        ok = sp.simplify(sp.expand(d1 - comm)) == 0
        out[name] = {"D1_equals_k.v": bool(ok), "D2_is_zero": bool(sp.simplify(sp.expand(d2)) == 0)}
    return out


def words_k2():
    """(X + D1 + D2)^3 with noncommuting letters, D1 of order k and D2 of order k^2: the order-k^2 words with no X first
    or last."""
    surv, allw = [], []
    for seq in itertools.product(["X", "D1", "D2"], repeat=3):
        order = sum({"X": 0, "D1": 1, "D2": 2}[s] for s in seq)
        if order != 2:
            continue
        allw.append(seq)
        if seq[0] != "X" and seq[-1] != "X":
            surv.append(seq)
    return surv, allw


def main(outdir=HERE):
    lines = []
    out = lines.append
    chk = {}
    st1 = json.loads((HERE / "d10_r2_hydrogen.json").read_text())
    tgt = json.loads((HERE / "d10_r2_step3_targets.json").read_text())
    s3a = json.loads((HERE / "d10_r2_l3_soft.json").read_text())
    assert st1["all_checks_pass"] and tgt["all_checks_pass"] and s3a["all_checks_pass"]
    loc = {"ln_mu": lnmu, "ln_K": lnK, "ln_Lambda": lnLam}
    S = sp.sympify(st1["soft_S"], locals=loc)
    T = sp.sympify(st1["tail_T"], locals=loc)
    out("W5 stage D10 part 5, step 3b: the soft regions of H_L1 and H_L2 at photon mass (d10_r2_l12_soft.py)")
    out("Units as in step 3a (alpha/pi per operator; blocks in alpha^2 times the kernel). Internal.")
    out("")

    bch = bch_checks()
    out("1. D1 = O(k) part of e^{-ik.r1} O e^{ik.r1} - O, against k.(i[O, r1]); D2 = its O(k^2) part:")
    for name, r in bch.items():
        out(f"   {name}: D1 = k.v {r['D1_equals_k.v']}; D2 = 0 {r['D2_is_zero']}")
    chk["1a_D1_equals_k.v_for_each_piece"] = all(r["D1_equals_k.v"] for r in bch.values())
    chk["1b_orbit_orbit_D2_zero_and_local_D2_zero"] = (bch["orbit-orbit form p1^x f p2^y + h.c."]["D2_is_zero"]
                                                      and bch["local potential (Darwin delta terms)"]["D2_is_zero"])
    chk["1c_p4_term_D2_not_zero_(so_2b_is_needed)"] = not bch["p^4 term"]["D2_is_zero"]

    surv, allw = words_k2()
    out(f"2. order-k^2 words of (X + D1 + D2)^3: {[' '.join(w) for w in allw]}; surviving: {[' '.join(w) for w in surv]}")
    chk["2_only_D1_X_D1_survives"] = surv == [("D1", "X", "D1")]

    Tavg, Lavg, okpol = h1.polarization_averages()
    chk["3a_polarization_averages_2/3_1/3"] = okpol
    om = sp.sqrt(k**2 + mu**2)

    def asym(expr):
        expr = sp.expand_log(sp.simplify(expr.replace(sp.asinh, lambda a: sp.log(a + sp.sqrt(a**2 + 1)))), force=True)
        s = sp.series(expr, mu, 0, 1).removeO()
        return sp.expand(sp.expand_log(s, force=True)).subs({sp.log(mu): lnmu, sp.log(K): lnK})

    I_T = asym(sp.integrate(k**2 / om**3, (k, 0, K)))
    F, resid, poly_part, Xs, ks, oms = h1.longitudinal_scalar_identity(-1)
    resid_k = sp.simplify(resid.subs(ks, k))
    # LS: measure (alpha/pi) k^2/omega, kernel residue -mu^2/k^2, n = 3 term (-1)^3 Y'^3/omega^4, word (k^2/3) <v.X v>
    I_LS = sp.simplify(sp.integrate(k**2 / om * resid_k * (-1) ** 3 * Lavg * k**2 / om**4, (k, 0, sp.oo)))
    soft_unit = sp.expand(Tavg * I_T + I_LS)
    tail_unit = sp.expand(Tavg * (lnK - lnLam))
    out(f"3. per unit <v.X v>: transverse {Tavg} x ({I_T}); longitudinal + scalar {I_LS}; soft = {soft_unit}")
    out(f"   d = 3 tail (2/3) ln(K/Lambda) = {tail_unit}; soft/2 - S = {sp.simplify(soft_unit / 2 - S)}; "
        f"tail/2 - T = {sp.simplify(tail_unit / 2 - T)}")
    chk["3b_LS_integral_1/9_per_unit"] = I_LS == sp.Rational(1, 9)
    chk["3c_soft_is_2S_and_tail_is_2T_per_unit"] = (sp.simplify(soft_unit - 2 * S) == 0
                                                     and sp.simplify(tail_unit - 2 * T) == 0)
    out("")
    out("4. blocks (alpha^2 times the kernel):")
    blocks = {}
    for blk, tkey in (("P1.P2", "P1P2"), ("q^2", "q2")):
        parts = tgt["E_L_parts"][blk]
        c1 = sp.Rational(parts["H_L1"]["c0"])
        c2 = sp.Rational(parts["H_L2"]["c0"])
        soft12 = sp.expand((c1 + c2) * S)
        soft3 = sp.sympify(s3a["blocks"][blk]["soft_E_L3"], locals=loc)
        soft = sp.expand(soft12 + soft3)
        req = sp.sympify(tgt[tkey]["soft_required"], locals=loc)
        H9 = sp.sympify(tgt[tkey]["H9_mu"], locals=loc)
        tail = sp.sympify(tgt[tkey]["tail"], locals=loc)
        group = sp.sympify(tgt[tkey]["group"])
        R2 = sp.expand(H9 - soft + tail + group)
        D7 = sp.sympify(tgt[tkey]["D7_block"], locals=loc)
        # control: H_L2's longitudinal + scalar part removed (per unit c0 it is I_LS/2 = 1/18)
        ctrl = sp.expand(H9 - (soft - c2 * I_LS / 2) + tail + group - D7)
        blocks[blk] = {"c0_H_L1": str(c1), "c0_H_L2": str(c2), "soft_H_L1_plus_H_L2": str(soft12),
                       "soft_E_L3": str(soft3), "soft_total": str(soft), "soft_required": str(req),
                       "R2_block": str(R2), "D7_block": str(D7), "control_no_LS_for_H_L2_R2_minus_D7": str(ctrl)}
        chk[f"4a_{blk}_soft_equals_required"] = sp.simplify(soft - req) == 0
        chk[f"4b_{blk}_R2_block_equals_D7"] = sp.simplify(R2 - D7) == 0
        chk[f"4c_{blk}_R2_block_free_of_ln_mu_ln_K"] = not R2.has(lnmu, lnK)
        chk[f"4d_{blk}_control_no_LS_for_H_L2_misses"] = sp.simplify(ctrl) != 0
        out(f"   {blk}: soft(H_L1 + H_L2) = ({c1} + {c2}) S; soft(E_L3) = {soft3} (step 3a)")
        out(f"      soft total = {soft}; required (run 27) = {req}")
        out(f"      R2 block = {R2}; D7 block = {D7}")
        out(f"      control (longitudinal photon blind to dj): R2 - D7 = {ctrl}")
    out("")
    out("Checks: " + ", ".join(f"{kk}: {'pass' if v else 'FAIL'}" for kk, v in chk.items()))
    allok = all(chk.values())
    out(f"All checks pass: {allok}")
    res = {"stage": "D10 part 5, step 3b (soft regions of H_L1 and H_L2 at photon mass; q^2 and P1.P2 blocks in R2)",
           "checks": chk, "all_checks_pass": bool(allok), "bch": bch,
           "words_k2_surviving": [" ".join(w) for w in surv], "per_unit_vXv": {"soft": str(soft_unit),
                                                                               "tail": str(tail_unit)},
           "blocks": blocks,
           "inputs": ["d10_r2_hydrogen.py and .json (S, T, kernel, averages)", "d10_r2_l3_soft.json (step 3a)",
                      "d10_r2_step3_targets.json (c0 of H_L1 and H_L2, H_9(mu), tail, group, D7's block)"]}
    (pathlib.Path(outdir) / "d10_r2_l12_soft.json").write_text(json.dumps(res, indent=1) + "\n")
    text = "\n".join(lines)
    (pathlib.Path(outdir) / "d10_r2_l12_soft_output.txt").write_text(text + "\n")
    print(text)
    return 0 if allok else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
