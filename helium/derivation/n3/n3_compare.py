"""N3: compare the blind numbers (results.json, committed in 7e68c53/d5e4799 before any RV1
output file was opened) with RV1's reviews/RV1/F_overall/thomson_*_output.txt.

Agreement rule for each number: |ours - RV1| <= half a unit of RV1's last printed digit
+ RV1's own stated numerical spread (relative 5e-7 for T_ex and for every number RV1 derives
from its T_ex, from its two routes: "largest relative difference ... 4.0e-07") + our u.
The first run applied the relative spread to T_ex values only, not to the orbital averages;
it flagged 4 of 197 numbers (3d remainder and 2p full value, 1.05 and 1.27 times that
stricter tolerance, one unit in RV1's 6th decimal). Its output is kept as
n3_compare_output_strict_rule.txt. Quantities that RV1 defines in a different but equivalent representation
(real- instead of imaginary-frequency kernel) are compared through invariants; the script
says which.

Values marked "post" are computed by this script with the N3 code after opening RV1's
files (extra s points, real-frequency response, averages of Phi_7); the blind values are
read from results.json.

Run: python helium/derivation/n3/n3_compare.py   (about 1 minute)
Output: n3_compare_output.txt, comparison.json.
"""
import json
import os
import re
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
RV1 = os.path.join(ROOT, "reviews", "RV1", "F_overall")
sys.path.insert(0, HERE)
import n3_kernel  # noqa: E402
import n3_tex  # noqa: E402

NUM = r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?"
ROWS = []
OUT = []


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    OUT.append(s)


def half_ulp(txt):
    txt = txt.strip()
    m = re.match(r"[-+]?\d*\.?(\d*)(?:[eE]([-+]?\d+))?$", txt)
    dec = len(m.group(1)) if m.group(1) else 0
    ex = int(m.group(2)) if m.group(2) else 0
    return 0.5 * 10.0 ** (ex - dec)


def compare(label, ours, rv1_txt, rel_spread=0.0, our_u=0.0, source="", note=""):
    rv = float(rv1_txt)
    tol = half_ulp(rv1_txt) + rel_spread * abs(rv) + our_u
    d = float(ours) - rv
    ok = abs(d) <= tol
    ROWS.append({"quantity": label, "ours": float(ours), "rv1": rv, "rv1_text": rv1_txt, "diff": d,
                 "tolerance": tol, "agree": ok, "file": source, "note": note})
    say(f"  {'AGREE   ' if ok else 'DISAGREE'} {label}: ours {float(ours):.12g}, RV1 {rv1_txt} (diff {d:.2e}, tol {tol:.1e}) {note}")
    return ok


def read(name):
    with open(os.path.join(RV1, name)) as fh:
        return fh.read().splitlines()


def main():
    mp.mp.dps = 30
    with open(os.path.join(HERE, "results.json")) as fh:
        R = json.load(fh)
    say("N3 comparison with RV1's thomson_*_output.txt (blind values from results.json; 'post' = computed after opening RV1)")
    g = n3_tex.Grid(16)
    g24 = n3_tex.Grid(24)

    def Tpost(s):
        a, b = g24.T(s), g.T(s)
        return a, 2 * abs(a - b)

    lnk0 = mp.mpf("2.984128555765498")
    C7 = mp.mpf(11) / 10 * mp.log(2) + mp.euler - mp.mpf(17) / 15
    Cphi = mp.mpf(32) / 3 * C7

    # ------------------------------------------------------------ n3 reference file
    f = "thomson_n3_reference_output.txt"
    say(f"\n== {f} ==")
    L = read(f)
    sec = None
    for line in L:
        if "ln k0 =" in line and "alpha =" in line:
            m = re.search(r"ln k0 = (" + NUM + r") ;\s+ln\(k0/2\) = (" + NUM + ")", line)
            compare("ln k0 (Z^2 Ry)", lnk0, m.group(1), source=f, note="(ours: Bethe log recomputed from W, n3_kernel_output.txt)")
            compare("ln(k0/2)", lnk0 - mp.log(2), m.group(2), source=f)
        if "3 C_f/(2 pi) =" in line:
            m = re.search(r"3 C_f/\(2 pi\) = (" + NUM + ")", line)
            compare("constant of Phi_7, 3C_f/(2pi) = (3/32)C_phi", C7, m.group(1), source=f, note="(ours exact: (11/10)ln2+gamma-17/15)")
        if line.startswith("1. T_ex"):
            sec = 1
        elif line.startswith("1b."):
            sec = "1b"
        elif line.startswith("2. Which"):
            sec = 2
        elif line.startswith("3. Helium"):
            sec = 3
        toks = line.split()
        if sec == 1 and len(toks) == 7 and toks[0] in R["T_ex_at_points"]:
            p = R["T_ex_at_points"][toks[0]]
            for j, nm in ((1, "route 1"), (2, "route 1, 2x panels"), (3, "route 2")):
                compare(f"T_ex({toks[0]}) vs RV1 {nm}", p["T_ex"], toks[j], rel_spread=5e-7, our_u=p["u_T_ex"], source=f)
            compare(f"Phi_7({toks[0]})", p["Phi7"], toks[5], source=f)
            compare(f"remainder T_ex - Phi_7 at s={toks[0]}", p["remainder_T_minus_Phi7"], toks[6], rel_spread=5e-7, source=f)
        if sec == "1b" and len(toks) == 5 and re.match(r"^\d+$", toks[0]):
            s = mp.mpf(toks[0])
            T, u = Tpost(s)
            F3 = -(3 * mp.pi**2 / 16) / s + (3 * mp.pi / 8) / s**2 - (135 * mp.pi / 32) / s**4
            compare(f"T_ex({toks[0]}) vs RV1 route 2 (post)", T, toks[2], rel_spread=5e-7, our_u=float(u), source=f)
            compare(f"F3({toks[0]}) (three-term far-zone series)", F3, toks[3], source=f,
                    note="(ours: c1, c2, c4 exact from the Mellin analysis)")
            ours_col = (T - F3) * s**5
            if s <= 40:
                # RV1's route 2 is accurate to about 1e-9 absolute; times s^5 that is 1e-9 s^5
                compare(f"(T_ex - F3) s^5 at s={toks[0]} (post)", ours_col, toks[4], our_u=1e-9 * float(s) ** 5, source=f,
                        note="(tolerance includes RV1's 1e-9 absolute accuracy times s^5)")
            else:
                say(f"  (not scored) (T_ex - F3) s^5 at s={toks[0]}: ours {mp.nstr(ours_col, 8)}, RV1 {toks[4]};"
                    f" RV1's 1e-9 accuracy times s^5 = {1e-9 * float(s) ** 5:.0f}, so its entry is rough, as it says")
        if sec == 2 and len(toks) == 5 and re.match(r"^\d\.?\d*e-\d+$|^0\.\d+$", toks[0]):
            key = {"1e-05": "1e-5", "0.0001": "1e-4", "0.001": "1e-3", "0.01": "1e-2"}.get(toks[0])
            if key is None:
                continue
            q = R["small_s"]["table"][key]
            sv = mp.mpf(toks[0])
            compare(f"T_ex({toks[0]})", q["T_ex"], toks[1], rel_spread=5e-7, source=f)
            compare(f"Phi_7({toks[0]})", n3_tex.Phi7(sv), toks[2], source=f)
            compare(f"remainder at s={toks[0]}", q["T_minus_Phi7"], toks[3], rel_spread=5e-7, source=f)
            compare(f"remainder/sqrt(s) at s={toks[0]}", q["ratio_to_sqrt_s"], toks[4], rel_spread=5e-7, source=f)
        if sec == 3 and len(toks) == 7 and toks[0] in ("2s", "2p", "3d"):
            a = R["orbital_averages_Z2_outer_charge1"]["values"][toks[0]]
            compare(f"E_rem({toks[0]}) [alpha^7 m], RV1 mesh {toks[1]}", a["E_remainder_alpha7m"], toks[6], rel_spread=5e-7,
                    our_u=a["u_E"], source=f)
            # post: the Phi_7 average (analytic) and the full model value = Phi_7 average + remainder
            n, l = {"2s": (2, 0), "2p": (2, 1), "3d": (3, 2)}[toks[0]]
            rr = sp.symbols("r", positive=True)
            from sympy.physics.hydrogen import R_nl
            u2 = (rr * R_nl(n, l, rr, 1)) ** 2
            # u^2/rho = sum_j a_j rho^j e^{-beta rho}; int rho^j e^{-beta rho} ln rho = j! beta^-(j+1) (psi(j+1) - ln beta)
            beta = sp.Rational(2, n)
            poly = sp.Poly(sp.expand(sp.simplify(u2 / rr * sp.exp(beta * rr))), rr)
            inv = sum(c * sp.factorial(j) / beta ** (j + 1) for (j,), c in poly.terms())
            lnav = sum(c * sp.factorial(j) / beta ** (j + 1) * (sp.polygamma(0, j + 1) - sp.log(beta)) for (j,), c in poly.terms())
            alpha = 1 / mp.mpf("137.035999084")
            Z = 2
            pref = 4 * mp.mpf(Z) ** 4 / (3 * mp.pi**2)
            K = mp.log(Z**2 * alpha) + lnk0 - mp.log(2) + C7
            phi7av = pref * 4 * mp.pi / 3 * (K * mp.mpf(str(sp.N(inv, 30))) + mp.mpf(str(sp.N(lnav, 30))))
            compare(f"<1/rho>({toks[0]})", mp.mpf(str(sp.N(inv, 30))), toks[3], source=f)
            compare(f"alpha^7 term (Phi_7 average) ({toks[0]}) (post)", phi7av, toks[4], source=f)
            compare(f"full model value (T_ex average) ({toks[0]}) (post)", phi7av + a["E_remainder_alpha7m"], toks[5],
                    rel_spread=5e-7, source=f)
        if "in MHz" in line and "remainders" in line:
            m = re.search(r"remainders (" + NUM + "), (" + NUM + "), (" + NUM + r"); exact 3d value (" + NUM + ")", line)
            av = R["orbital_averages_Z2_outer_charge1"]["values"]
            for j, nm in ((1, "2s"), (2, "2p"), (3, "3d")):
                compare(f"E_rem({nm}) [MHz]", av[nm]["E_remainder_MHz"], m.group(j), source=f,
                        note="(ours uses CODATA 2018 hartree; RV1 1 alpha^7 m = 0.1361544 MHz)")

    # ------------------------------------------------------------ model file
    f = "thomson_model_output.txt"
    say(f"\n== {f} ==")
    for line in read(f):
        if line.strip().startswith("f(0) ="):
            m = re.search(r"f\(0\) = (" + NUM + ")", line)
            compare("f(0) (same value in both representations: sets the log coefficient)", -2 * mp.pi / 3, m.group(1), source=f)
        if "Int_0^inf f(x) dx =" in line:
            m = re.search(r"dx = (" + NUM + ")", line)
            compare("alpha^6 normalization: RV1's int f dx vs our far-zone c1 = -(pi/16) tau(0) int S1 dt",
                    R["large_s"]["coefficients"]["c1"], m.group(1), source=f,
                    note="(both are -3 pi^2/16: the alpha^6 term in units of the prefactor; different representations)")
        if line.strip().startswith("P(0) ="):
            m = re.search(r"P\(0\) = (" + NUM + ")", line)
            compare("P(0) = -J(0) (TRK sum)", -n3_kernel.J(mp.mpf("1e-25")), m.group(1), source=f)
        m = re.match(r"\s+k = (" + NUM + r")\s+closed form (" + NUM + r")\s+basis-set solve (" + NUM + ")", line)
        if m:
            k = mp.mpf(m.group(1))
            compare(f"P({m.group(1)}) = -J(k) at real k (post)", -n3_kernel.J(k), m.group(2), source=f,
                    note="(our Lerch closed form evaluated at real photon energy)")
        if "Bethe logarithm from this P(k)" in line:
            m = re.search(r"P\(k\): (" + NUM + ")", line)
            compare("Bethe logarithm ln k0", lnk0, m.group(1), source=f)
        m = re.match(r"\s+t = (" + NUM + r")\s+\(W - 2/t\) t\^\(3/2\) = (" + NUM + ")", line)
        if m:
            t = mp.mpf(m.group(1))
            mp.mp.dps = 40
            W1 = 1 - t * n3_kernel.J(t)          # RV1's real-frequency kernel sum |p|^2 w/(w+t)
            val = (W1 - 2 / t) * t ** mp.mpf(1.5)
            mp.mp.dps = 30
            compare(f"real-frequency kernel (W1 - 2/t) t^1.5 at t={m.group(1)} (post)", val, m.group(2), source=f,
                    note="(W1 = <p^2> - t J(t); our imaginary-frequency W has the -4 t^-1.5 tail, same J)")
        if "model gives 3 C_f/(2 pi)" in line:
            m = re.search(r"= (" + NUM + ")", line)
            compare("constant 3C_f/(2pi) (model)", C7, m.group(1), source=f)

    # ------------------------------------------------------------ euclid file
    f = "thomson_crosscheck_euclid_output.txt"
    say(f"\n== {f} ==")
    for line in read(f):
        if line.startswith("kernel: tau(0)"):
            m = re.search(r"tau\(0\) = (\S+), tau'\(0\) = (\S+)", line)
            t0 = sp.sympify(m.group(1).rstrip(","))
            t1 = sp.sympify(m.group(2))
            ok0 = sp.simplify(t0 - sp.Integer(6) / (64 * sp.pi**2)) == 0
            ok1 = sp.simplify(t1 - sp.Rational(-32, 3) / (64 * sp.pi**2)) == 0
            for lab, ok, ours, rv in (("tau(0)", ok0, "6/(64 pi^2)", m.group(1)), ("tau'(0)", ok1, "(-32/3)/(64 pi^2)", m.group(2))):
                ROWS.append({"quantity": f"Euclidean kernel {lab} (exact)", "ours": ours, "rv1": rv, "agree": ok, "file": f})
                say(f"  {'AGREE   ' if ok else 'DISAGREE'} Euclidean kernel {lab}: ours {ours}, RV1 {rv} (exact; our tau = 64 pi^2 rho^2 Tr D^2)")
        if line.startswith("sum rules of the spectrum"):
            m = re.findall(r"S\((\d)\) = (" + NUM + ")", line)
            ours = {"0": mp.mpf(2) / 3 * mp.mpf(3) / 2, "1": mp.mpf(2) / 3 * 1, "2": mp.mpf(2) / 3 * 2}
            for kk, v in m:
                compare(f"oscillator-strength sum S({kk}) = (2/3) sum|p|^2 w^({kk}-1)", ours[kk], v, source=f,
                        note="(ours: TRK 3/2, <p^2> = 1, tail coefficient 2 of W)")
        if "ln k0 =" in line and "Bethe" in line:
            m = re.search(r"ln k0 = (" + NUM + ")", line)
            compare("Bethe logarithm (Euclid spectrum)", lnk0, m.group(1), source=f)
        toks = line.split()
        if len(toks) == 5 and re.match(r"^\d+\.?\d*$", toks[0]) and re.match(r"^-?\d+\.\d+$", toks[1]):
            T, u = Tpost(mp.mpf(toks[0]))
            compare(f"T_ex({toks[0]}) vs RV1 Euclidean route (post)", T, toks[1], rel_spread=5e-7, our_u=float(u), source=f)
            compare(f"T_ex({toks[0]}) vs RV1 thomson_remainder.py (post)", T, toks[2], rel_spread=5e-7, our_u=float(u), source=f)

    # ------------------------------------------------------------ remainder file
    f = "thomson_remainder_output.txt"
    say(f"\n== {f} ==")
    sec = None
    for line in read(f):
        if line.startswith("C_f ="):
            m = re.search(r"C_f = (" + NUM + r") ;\s+ln\(k0/2\) = (" + NUM + ")", line)
            compare("C_f = (pi/16) C_phi", mp.pi / 16 * Cphi, m.group(1), source=f)
        if line.startswith("1. T_ex"):
            sec = 1
        elif line.startswith("2. Leading"):
            sec = 2
        elif line.startswith("3. Helium"):
            sec = 3
        elif line.startswith("4. The 1/Z"):
            sec = 4
        toks = line.split()
        if sec == 1 and len(toks) == 7 and re.match(r"^\d+\.?\d*$", toks[0]):
            s = mp.mpf(toks[0])
            T, u = Tpost(s)
            P7 = n3_tex.Phi7(s)
            compare(f"T_ex({toks[0]}) (post)", T, toks[1], rel_spread=5e-7, our_u=float(u), source=f)
            compare(f"Phi_7({toks[0]})", P7, toks[2], source=f)
            compare(f"remainder({toks[0]}) (post)", T - P7, toks[3], rel_spread=5e-7, source=f)
            compare(f"remainder/sqrt(s) at {toks[0]} (post)", (T - P7) / mp.sqrt(s), toks[5], rel_spread=5e-7, source=f)
        if sec == 2 and "coefficient -4 sqrt(2) C_B =" in line:
            m = re.search(r"C_B = (" + NUM + ")", line)
            compare("small-s coefficient c (T_ex - Phi_7 -> c sqrt(s))", R["small_s"]["c_half"], m.group(1), source=f,
                    note="(ours exact: 16 pi^(3/2)(4 - 53 sqrt2)/231)")
        if sec == 2 and "C_B = Int" in line:
            m = re.search(r"= (" + NUM + r")\s*$", line)
            # RV1's C_B uses its real-frequency f; the invariant is -4 sqrt2 C_B = c
            compare("C_B (RV1's real-frequency f) = c/(-4 sqrt2)", mp.mpf(R["small_s"]["c_half"]) / (-4 * mp.sqrt(2)), m.group(1),
                    source=f, note="(via the invariant c; RV1's tail -4 sqrt2 t^-1.5 vs our -4 t^-1.5)")
        if sec == 3 and line.strip().startswith(("2s, zeff = 1 ", "2p, zeff = 1 ", "3d, zeff = 1 ")):
            nm = line.split(",")[0].strip()
            t2 = line.split()
            a = R["orbital_averages_Z2_outer_charge1"]["values"][nm]
            compare(f"E_rem({nm}, zeff = 1) [alpha^7 m]", a["E_remainder_alpha7m"], t2[8], rel_spread=5e-7, our_u=a["u_E"], source=f)
        if sec == 3 and "zeff = 1." in line:
            say(f"  (not compared, outside N3's list: {line.strip()[:40]}...)")
    say("  (not compared: section 4 of thomson_remainder_output.txt, the 1/Z-limit table with the outer orbital of"
        " charge Z and the all-order data; outside N3's list)")
    for other in ("thomson_real_wavefunction_output.txt", "thomson_allorder_test_output.txt", "thomson_group_N_output.txt"):
        say(f"\n== {other} == not compared: real 2^3S wave function, all-order data or group N; outside N3's list of quantities")

    nagree = sum(1 for r in ROWS if r["agree"])
    say(f"\nSUMMARY: {nagree} of {len(ROWS)} compared numbers agree; disagreements: "
        + (", ".join(r["quantity"] for r in ROWS if not r["agree"]) or "none"))
    with open(os.path.join(HERE, "n3_compare_output.txt"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    with open(os.path.join(HERE, "comparison.json"), "w") as fh:
        json.dump({"n_compared": len(ROWS), "n_agree": nagree, "rows": ROWS}, fh, indent=1, default=str)
    return nagree == len(ROWS)


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
