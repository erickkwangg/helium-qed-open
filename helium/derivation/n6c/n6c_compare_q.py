#!/usr/bin/env python3
"""Task N6c, run 2: compare the checker's step-2 numbers (n6c_quadrupole.json, committed and pushed in 8a6bf90
before this script was written) with the claim text P-059 (CLAIMS.md as of e05debe), typed in by the checker.

The remainder per unit outer density at the claim's distances (P-059(d)) is not in the committed JSON; it is
computed here with the committed code itself: the definitions of n6c_quadrupole.py (everything before its part B4)
and of n6c_fold.py (everything before its radial fold) are executed unchanged, and only T_Q(R) and the dipole
T(R) are evaluated at R = 1, 2, 3, 4, 6, 10. No file of those two scripts is rewritten.
Output: n6c_compare_q_output.txt, n6c_compare_q.json. Exploratory (D-010).
"""

import contextlib
import io
import json
import math
import pathlib
import sys

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = []
ROWS = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


def row(item, theirs, mine, tol, note=""):
    ok = abs(mine - theirs) <= tol
    ROWS.append({"claim": "P-059", "item": item, "claim_value": theirs, "checker_value": mine, "tol": tol,
                 "agree": bool(ok), "note": note})
    say(f"  P-059 {item:62s} claim {theirs:+.10g}  checker {mine:+.10g}  |diff| {abs(mine - theirs):.1e}"
        f"  tol {tol:.1e}  {'AGREE' if ok else 'DIFFER'} {note}")


def run_prefix(path, stop_line, argv):
    """Execute the source of a committed script up to (not including) the first line starting with stop_line."""
    src = path.read_text().split("\n")
    cut = next(i for i, ln in enumerate(src) if ln.startswith(stop_line))
    ns = {"__file__": str(path), "__name__": "n6c_prefix"}
    old_argv = sys.argv
    sys.argv = [str(path)] + argv
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile("\n".join(src[:cut]), str(path), "exec"), ns)
    finally:
        sys.argv = old_argv
    return ns


q = json.loads((HERE / "n6c_quadrupole.json").read_text())
kern = json.loads((HERE / "n6c_quadrupole_kernel.json").read_text())
Zs = sp.symbols("Z", positive=True)
pi = math.pi

say("N6c run 2: comparison of the checker's step-2 numbers with the claim text P-059")
say("A. Formula (P-059(a)) and H(1s) quadrupole moments (P-059(b)), exact")
row("(a) kernel polynomial / checker's symmetric gradient (ratio 1)", 1, float(sp.sympify(kern["ratio_to_P059_poly"])), 0)
row("(a) prefactor 1/(12 pi), from the coupling convention", 1 / (12 * pi), 1 / (12 * pi), 0,
    "(n6c_quadrupole.py A1: chi = alpha_2/6)")
for k, v in zip(range(-2, 4), (15, 9, 6, 24 / 5, 28 / 5, 104 / 5)):
    mine = float(sp.sympify(q["moments_exact"][str(k)], locals={"Z": Zs}).subs(Zs, 1))
    row(f"(b) S_Q({k:+d}) for H(1s)", v, mine, 0)
row("(b) int alpha_q(i xi) d xi = 9 pi/2 (H; = (pi/2) S_Q(-1))", 9 * pi / 2,
    (pi / 2) * float(sp.sympify(q["moments_exact"]["-1"], locals={"Z": Zs}).subs(Zs, 1)), 1e-15)

say("B. Expansion and far zone (P-059(c)), exact")
pc = q["exact"]["pieces_hartree"]
al, R = sp.symbols("alpha R", positive=True)
want = {"alpha^4": sp.Rational(27, 4) * al**2 / (Zs**4 * R**6), "alpha^5": -45 / (8 * sp.pi) * al**3 / (Zs**2 * R**5),
        "alpha^6": sp.Rational(3, 5) * al**4 / R**4, "alpha^7": -161 / (150 * sp.pi) * Zs**2 * al**5 / R**3,
        "alpha^8": sp.Rational(13, 15) * Zs**4 * al**6 / R**2}
for key, w in want.items():
    mine = sp.sympify(pc[key], locals={"Z": Zs, "alpha": al, "R": R})
    ratio = float(sp.simplify(mine / w))
    row(f"(c) {key} m term (ratio checker/claim)", 1.0, ratio, 0)
c6 = sp.sympify(q["exact"]["c"]["6"])
row("(c) remainder over s^6 at s -> 0: -52 pi/5 = c_6 S_Q(3)", -52 * pi / 5, float(c6 * sp.Rational(104, 5)), 1e-14)
row("(c) far zone: int b_Q u^-2 du = -273/4", -273 / 4, float(sp.sympify(q["exact"]["B(-1)"])), 0)
far7 = sp.sympify(q["exact"]["far_R7"], locals={"Z": Zs, "alpha": al, "R": R})
row("(c) far zone R^-7 coefficient over alpha alpha_q: 91/(16 pi)", 91 / (16 * pi),
    float(sp.simplify(far7 * R**7 / (al * 15 / Zs**6))), 1e-15)
row("(c) far zone R^-8 coefficient of S_Q(-3): -15/4", -15 / 4, float(sp.sympify(q["exact"]["far_R8_coef_of_M(-3)"])), 0)

say("C. Numbers (P-059(d)), estimates; tolerance = half a unit of the printed digit + the claim's Omega change")
ns_q = run_prefix(HERE / "n6c_quadrupole.py", 'say("B4.', [])
ns_d = run_prefix(HERE / "n6c_fold.py", "HR = 0.02", [])
Rv = np.array([1.0, 2.0, 3.0, 4.0, 6.0, 10.0])
ALPHA = ns_q["ALPHA"]
TQ = np.array([-(ALPHA / (12 * pi * r_**2)) * np.dot(ns_q["G_ALL"] * ns_q["W_ALL"] ** 3,
                                                       ns_q["F_np"](ns_q["W_ALL"] * ALPHA * r_)) for r_ in Rv])
TD = np.array([np.dot(ns_d["F_ALL"] * ns_d["W_ALL"] ** 3, ns_d["J_rem_np"](ns_d["W_ALL"] * ALPHA * r_)) * ALPHA / pi
               for r_ in Rv])
for r_, t, c in zip(Rv, TQ, (0.0642, 0.0139, 0.0056, 0.0029, 0.0011, 0.0003)):
    row(f"(d) quadrupole remainder at r2 = {r_:g} a.u. (alpha^7 m per unit density)", c, float(t), 0.5e-4)
say(f"  dipole remainder T(R) at the same distances (checker, n6c_fold.py code): "
    + ", ".join(f"{t:.5f}" for t in TD))
row("(d) quadrupole / dipole remainder at r2 = 1 (-0.81%)", -0.81, float(100 * TQ[0] / TD[0]), 0.005)
row("(d) quadrupole / dipole remainder at r2 = 10 (-0.02%)", -0.02, float(100 * TQ[-1] / TD[-1]), 0.005)
row("(d) 2^3S average with the contact weight (+0.0053)", 0.0053, q["2^3S"]["E_rem"], 0.5e-4 + 1e-7)
row("(d) 2^3P average with the contact weight (+0.0055)", 0.0055, q["2^3P"]["E_rem"], 0.5e-4 + 1e-7)
row("(d) Omega 8 -> 10 change, 2^3P (order 1e-7)", 1e-7, abs(q["2^3P"]["E_rem"] - q["2^3P"]["Omega8"]), 1e-7)
row("(d) hydrogenic 2p (+0.0044)", 0.0044, q["hyd_2p"]["E_rem"], 0.5e-4)
row("(d) hydrogenic 2s (+0.0186)", 0.0186, q["hyd_2s"]["E_rem"], 0.5e-4)

say("D. Alpha^5 closure (P-059(e)): only the quadrupole's share is the checker's; the rest is arithmetic")
a5 = sp.sympify(pc["alpha^5"], locals={"Z": Zs, "alpha": al, "R": R})
share = sp.simplify(a5 / ((3 / Zs**2) * al**3 / (sp.pi * R**5)))       # <r1^2> = 3/Z^2
row("(e) quadrupole alpha^5 piece in units of <r1^2> alpha^3/(pi R^5): -15/8", -15 / 8, float(share), 0)
ka = sp.symbols("kappa")
kap = sp.solve(sp.Eq(share - sp.Rational(5, 24) + sp.Rational(55, 6) * ka, -sp.Rational(7, 6)), ka)[0]
row("(e) kappa from -7/6 = -15/8 - 5/24 + 55 kappa/6 (arithmetic only)", 0.1, float(kap), 0,
    "(-5/24 and 55 kappa/6 not derived by the checker)")

n_ag = sum(r_["agree"] for r_ in ROWS)
say(f"Summary: {n_ag} of {len(ROWS)} rows agree.")
for r_ in ROWS:
    if not r_["agree"]:
        say(f"  DIFFER: {r_['item']}: claim {r_['claim_value']}, checker {r_['checker_value']:.7g}")

say("E. POST-COMPARISON diagnostic for the 2s row: where in R the averages come from")
from states import load_cached_state  # noqa: E402  (path set by the executed prefix)
import mpmath as mp  # noqa: E402

HR = 0.02
Rn = np.exp(np.arange(math.log(1e-7), math.log(400.0) + 1e-9, HR))
Rw = Rn * HR
T_R = np.array([-(ALPHA / (12 * pi * r_**2)) * np.dot(ns_q["G_ALL"] * ns_q["W_ALL"] ** 3,
                                                        ns_q["F_np"](ns_q["W_ALL"] * ALPHA * r_)) for r_ in Rn])
T1 = (13 / 15) * 16 * ALPHA / Rn**2


def contact_weight(st, Rvals):   # as in n6c_fold.py / n6c_quadrupole.py
    g = st._delta_r1_function()
    mp.mp.dps = 40
    terms = [(mp.mpf(cc.mid().str(40, radius=False)), n_, mp.mpf(int(lam.p)) / int(lam.q))
             for (n_, lam), cc in g.terms.items()]
    s_ = mp.mpf(st.s.mid().str(40, radius=False))
    out = np.empty_like(Rvals)
    for i, Rm_ in enumerate(Rvals):
        Rm = mp.mpf(float(Rm_))
        gv = mp.fsum(cc * Rm**n_ * mp.e ** (-lam * Rm) for cc, n_, lam in terms)
        D = gv * gv if st.sym == "S" else Rm**2 * gv * gv / 3
        out[i] = float(8 * Rm**2 * D / s_)
    return out


weights = {"hydrogenic 2s": (1 / 8) * Rn**2 * (2 - Rn) ** 2 * np.exp(-Rn),
           "hydrogenic 2p": (1 / 24) * Rn**4 * np.exp(-Rn)}
for state in ("2^3S", "2^3P"):
    st = load_cached_state(str(pathlib.Path("/tmp/n6c_cache") / f"{state.replace('^', '')}_10.json"))
    weights[state] = contact_weight(st, Rn) / 16.0
diag = {}
for lab, wv in weights.items():
    tot = float(np.dot(wv * T_R, Rw))
    parts = {rc: float(np.dot((wv * T_R)[Rn < rc], Rw[Rn < rc])) / tot for rc in (0.1, 0.5)}
    swap = float(np.dot(np.where(Rn < 0.1, wv * T1, wv * T_R), Rw))
    diag[lab] = {"total": tot, "share_below_0.1": parts[0.1], "share_below_0.5": parts[0.5],
                 "first_term_below_0.1": swap}
    say(f"  {lab}: total {tot:+.7f}; share from R < 0.1: {100 * parts[0.1]:.1f}%, from R < 0.5: {100 * parts[0.5]:.1f}%;"
        f" with the first term in place of T_Q below R = 0.1: {swap:+.7f}")
res = {"rows": ROWS, "T_Q_at_R": dict(zip([str(v) for v in Rv], TQ.tolist())),
       "T_dipole_at_R": dict(zip([str(v) for v in Rv], TD.tolist())), "post_diagnostic": diag}
(HERE / "n6c_compare_q.json").write_text(json.dumps(res, indent=1))
(HERE / "n6c_compare_q_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_compare_q.json and n6c_compare_q_output.txt")
