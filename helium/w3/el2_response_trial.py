#!/usr/bin/env python3
"""W3 step 3 (2^3S, E_L2): a first look at the response P_L2(k) from one 3P basis. A TRIAL, not a rule:
it gives no value of E_L2 and none of its numbers is compared with a published one. It exists to show that
the pipeline of el2_helium.py works end to end and what the production basis and quadrature must fix.
Every number is an estimate.

    python helium/w3/el2_response_trial.py [--omega-s 8] [--omega-p 4] [--ladder 10 40 160] [--order 8]

Basis (R3c's design for the dipole response, helium/checks/r3c/lk_he.py `basis_lk`, in pstate.py's
functions Phi_m = r1_m phi(r1, r2, r12) - r2_m phi(r2, r1, r12)): the bulk pairs (5/2, 4/5) and (4/5, 5/2)
to Omega_P, and for each steep exponent kappa the pairs (kappa, 4/5) and (kappa, 5/2) with a <= 1, c <= 1 to
Omega_P - 1 (the electron that carries the vector is the steep one).

What it prints.
1. Per basis function: the quadrature b_N against the exact rational b_N of helium/w2/bethe_log.py, the
   only direct measure we have of the quadrature error on steep functions (a_N has no exact form here).
2. Sum rules of the pseudostates: sum w/omega (2/3) = 2 electrons (Thomas-Reiche-Kuhn), sum w = <P^2>_N,
   and the closure of the new vector, -3 sum alpha beta / s, which tends to A_2 for a complete basis.
3. k P_L2(k) on a grid, beside A_2 + B_2/sqrt(k) + C_2 ln k/k with A_2 from el2_a2_23S.json and
   B_2 = -sqrt(2) Z^2 <4 pi (delta_1 + delta_2)>, C_2 = (Z^3/2) <4 pi (delta_1 + delta_2)> (YPP18 lines 820, 834;
   the delta functions exact for the variational state), and k times the remainder, which tends to D_2
   where the basis still follows the tail.
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_helium as el2  # noqa: E402
from bethe_log import gradient_vector  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from states import solve_state  # noqa: E402


def trial_basis(omega_p, ladder):
    fs = pstate_set(omega_p, "5/2", "4/5") + pstate_set(omega_p, "4/5", "5/2")
    for kap in ladder:
        for other in ("4/5", "5/2"):
            fs += [f for f in pstate_set(omega_p - 1, kap, other) if f.a <= 1 and f.c <= 1]
    return fs


def steep_breaks(ladder, reach=16):
    """Radii 2^j / (2 kappa_max), from half a decay length of the steepest exponent up to `reach` decay lengths
    of the least steep one (16 in trial C; trial C2 shows that 16 is too few)."""
    ks = [float(eval(k)) for k in ladder]
    out, x = [], 0.5 / max(ks)
    while x <= reach / min(ks):
        out.append(x)
        x *= 2
    return out


def steep_check(st, args):
    """Trial C (a diagnostic): does a rule with panels scaled to 1/kappa repair the quadrature on steep functions?
    The only quantity looked at is b_N, which has an exact value."""
    pb = [f for f in trial_basis(args.omega_p, args.ladder) if float(f.alpha.p) / float(f.alpha.q) >= 10]
    bx = gradient_vector(pb, st.basis, st.x)
    bxf = np.array([float(bx[i, 0].mid()) for i in range(len(pb))])
    extra = steep_breaks(args.ladder, args.reach)
    lines = [f"Trial C (reach {args.reach:g}): 2^3S Omega_S = {args.omega_s}, {len(pb)} steep 3P functions, ladder {args.ladder}, "
             f"order {args.order}",
             f"extra break points of the middle variable: {len(extra)} radii from {extra[0]:.3g} to {extra[-1]:.3g}",
             "largest |b(quadrature) - b(exact)| / largest |b| per exponent pair:",
             "   %-14s %-12s %-12s" % ("pair", "H5's rule", "steep rule")]
    res = {}
    for name, rule in (("h5", None), ("steep", el2.steep_rule(args.order, extra))):
        if name == "h5" and args.skip_h5:      # trial C2: only the steep rule (the first column repeats the second)
            continue
        t = time.time()
        vec = el2.source_vectors(st, pb, n=args.order, rule=rule)
        res[name] = (vec, time.time() - t, (2 * len(el2.qd.triangle_rule(args.order)[0])) if rule is None else rule[0].size)
    report = {}
    for key in sorted({(str(f.alpha), str(f.beta)) for f in pb}, key=lambda t: (float(eval(t[0])), t[1])):
        idx = [i for i, f in enumerate(pb) if (str(f.alpha), str(f.beta)) == key]
        err = {n: float(np.max(np.abs(res[n][0]["b"][idx] - bxf[idx])) / np.max(np.abs(bxf[idx]))) for n in res}
        if "h5" in res:
            da = float(np.max(np.abs(res["steep"][0]["a"][idx] - res["h5"][0]["a"][idx])) / np.max(np.abs(res["steep"][0]["a"][idx])))
            report[f"{key[0]}, {key[1]}"] = {"b_h5": err["h5"], "b_steep": err["steep"], "a_h5_minus_steep_rel": da}
            lines.append("   (%5s, %3s)   %-12.1e %-12.1e   a_N moves by %.1e" % (key[0], key[1], err["h5"], err["steep"], da))
        else:
            report[f"{key[0]}, {key[1]}"] = {"b_steep": err["steep"]}
            lines.append("   (%5s, %3s)   %-12s %-12.1e" % (key[0], key[1], "not run", err["steep"]))
    lines.append("; ".join(f"{'H5 rule' if n == 'h5' else 'steep rule'}: {res[n][2]} points, {res[n][1]:.0f} s" for n in res))
    text = "\n".join(lines) + "\n"
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text)
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(
            {"label": "trial C (diagnostic); estimates", "ladder": args.ladder, "order": args.order, "extra": extra,
             "pairs": report}, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega-s", type=int, default=8)
    ap.add_argument("--omega-p", type=int, default=4)
    ap.add_argument("--ladder", nargs="*", default=["10", "40", "160"])
    ap.add_argument("--order", type=int, default=8)
    ap.add_argument("--out")
    ap.add_argument("--steep-check", action="store_true",
                    help="only the steep functions: b by H5's rule and by el2_helium.steep_rule against the exact b")
    ap.add_argument("--reach", type=float, default=16, help="steep check: decay lengths of the least steep exponent covered")
    ap.add_argument("--skip-h5", action="store_true", help="steep check: do not repeat H5's rule")
    args = ap.parse_args()
    t0 = time.time()
    st = solve_state("2^3S", args.omega_s)
    if args.steep_check:
        return steep_check(st, args)
    pb = trial_basis(args.omega_p, args.ladder)
    S, T, V, W = build_components_p(pb)
    H = T - 2 * V + W
    vec = el2.source_vectors(st, pb, n=args.order)
    bx = gradient_vector(pb, st.basis, st.x)
    bx = [bx[i, 0] for i in range(len(pb))]
    bxf = np.array([float(v.mid()) for v in bx])
    s = float(st.s.mid())
    print(f"2^3S Omega_S = {args.omega_s} (N = {len(st.basis)}), 3P basis N = {len(pb)}, ladder {args.ladder}, "
          f"order {args.order}; built in {time.time() - t0:.0f} s", flush=True)

    # 1. quadrature against exact, per exponent pair
    print("\n1. b_N by quadrature against the exact b_N: largest |difference| / largest |b| per exponent pair")
    report = {}
    for key in sorted({(str(f.alpha), str(f.beta)) for f in pb}, key=lambda t: (float(eval(t[0])), t[1])):
        idx = [i for i, f in enumerate(pb) if (str(f.alpha), str(f.beta)) == key]
        err = float(np.max(np.abs(vec["b"][idx] - bxf[idx])) / np.max(np.abs(bxf[idx])))
        report[f"{key[0]}, {key[1]}"] = err
        print(f"   ({key[0]:>5}, {key[1]:>3}): {len(idx):3d} functions, {err:.1e}")

    # 2. pseudostates and sum rules
    omegas, (alpha, beta, beta_q) = el2.pseudostates(H, S, st.energy, [list(vec["a"]), bx, list(vec["b"])])
    w = 3 * beta**2 / s
    trk = (2 / 3) * float(np.sum(w / omegas))
    closure = -3 * float(np.sum(alpha * beta)) / s
    closure_q = -3 * float(np.sum(alpha * beta_q)) / s
    a2 = json.loads((HERE / "el2_a2_23S.json").read_text())["rule"]["value"]
    print(f"\n2. lowest omega {omegas.min():.6f}, highest {omegas.max():.3e}")
    print(f"   Thomas-Reiche-Kuhn (2/3) sum w/omega = {trk:.8f}   (2 for a complete basis)")
    print(f"   sum w = <P^2>_N = {float(np.sum(w)):.8f}")
    print(f"   closure of the new vector, -3 sum alpha beta / s = {closure:.6f}   (A_2 of rule A2: {a2:.6f})")
    print(f"   the same with the quadrature b: {closure_q:.6f}")

    # 3. the response against the leading tail
    q = 2 * float(st.Q1().mid())                      # <4 pi (delta_1 + delta_2)>
    B2, C2 = -math.sqrt(2) * el2.Z**2 * q, el2.Z**3 / 2 * q
    ks = np.array([0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 1e5])
    kp = ks * el2.pl2(ks, omegas, alpha, beta, s)
    print(f"\n3. <4 pi (delta_1 + delta_2)> = {q:.9f} (exact for this state), B_2 = {B2:.6f}, C_2 = {C2:.6f}")
    print("   %-9s %-14s %-14s %s" % ("k", "k P_L2(k)", "A2+B2/sqrt k+C2 ln k/k", "k (difference)"))
    rows = []
    for k, v in zip(ks, kp):
        lead = a2 + B2 / math.sqrt(k) + C2 * math.log(k) / k
        rows.append({"k": float(k), "kP": float(v), "lead": lead, "k_times_rest": float(k * (v - lead))})
        print("   %-9g %-14.6f %-22.6f %.4f" % (k, v, lead, k * (v - lead)))
    if args.out:
        out = {"label": "trial (diagnostic), no value of E_L2; estimates", "omega_s": args.omega_s, "omega_p": args.omega_p,
               "ladder": args.ladder, "order": args.order, "N_P": len(pb), "b_quadrature_error": report,
               "trk": trk, "closure": closure, "closure_quadrature_b": closure_q, "A2_rule": a2,
               "delta_sum_4pi": q, "B2": B2, "C2": C2, "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
