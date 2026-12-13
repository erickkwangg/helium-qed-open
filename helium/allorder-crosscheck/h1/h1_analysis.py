"""H1: where in the 1/Z^1 part is R2's deviation? (exploratory, DEVIATIONS.md D-003)

Follows helium/allorder-crosscheck/h1/PLAN.md (committed in a28b8e5 before this script existed).
Splits the all-order comparison of R2 into the three all-order contributions of YPP22a
(screened self-energy SE, Table 1; screened vacuum polarization VP, Table 2; two-photon
exchange 2ph = N, Table 3), with the alpha-expansion coefficients split per contribution where
a published formula allows it (PLAN.md section 2), and runs:

  section 3  lower-order tests D5 (alpha^5, a50) and D6 (alpha^6, a60) per contribution;
  section 4  the alpha^7 total with every known coefficient fixed (CR0 = R2's G_nlog), with
             constraints released (CR1, CR2), the joint fit JF, and the decomposition of the
             extrapolated value and of its model dependence into R = SE + VP and N = 2ph;
  section 5  both uncertainty rules (R2 and ALT) and the verdicts;
  section 6  the state-pattern comparison.

Reuses R2's input reader and weighted least squares (analysis/r2_analysis.py, loaded by path).
Every number is an estimate (published numerical error estimates propagated as stated); nothing
here is certified. mpmath at 50 digits, repeated at 80.

Run from the repository root:  python helium/allorder-crosscheck/h1/h1_analysis.py
Writes h1_output.txt and h1_results.json next to this file.
"""
import csv
import importlib.util
import json
import pathlib
import sys

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
R2_PATH = HERE.parent / "analysis" / "r2_analysis.py"


def _load_r2():
    spec = importlib.util.spec_from_file_location("r2_analysis_for_h1", R2_PATH)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


R2 = _load_r2()
STATES = list(R2.STATES)                      # 2^3S_1, 2^3P_0, 2^3P_2
GROUPS = ["SE", "VP", "N", "R", "TOT"]        # N = two-photon exchange; R = SE + VP
DPS_MAIN, DPS_CHECK = 50, 80
RANGES = R2.RANGES                            # A: Z <= 40, B: Z <= 30, C: Z <= 20
CONVENTIONS = {"P-N": "fs6 -> 2ph (primary)", "P-R": "fs6 -> SE"}


def read_inputs():
    rows = list(csv.DictReader(open(HERE / "h1_inputs.csv", newline="")))
    return {(r["name"], r["state"]): r for r in rows}


H1_IN = read_inputs()


def hu_digits(value_str):
    """Half a unit in the last digit of a plain decimal string."""
    s = value_str.lstrip("-")
    return mp.mpf(5) * mp.mpf(10) ** (-(len(s.split(".")[1]) + 1))


# ---------------------------------------------------------------------------------------------
# Inputs: R2's per-point data and coefficients, plus the 2^3P_1 rows (centroid) and l0, l1.


def params(state):
    """All published numbers for one state as {name: (value, h)}; h = stated uncertainty or
    half a unit in the last printed digit (as R2)."""
    pts, coef = R2.inputs(state)
    P = dict(coef)
    sp = R2.STATES[state]["sp"]
    if sp == "P":   # the other two J rows of Table 5, for the centroid (the own row is a50, a60)
        for J in "012":
            if J == state[-1]:
                continue
            for k in ("a50", "a60"):
                r = R2.pick(R2.T5, row=f"2^3P_{J}", column=k)
                P[f"{k}(P{J})"] = (R2.num(r["value"]), R2.stated_or_half_unit(r))
    key = "2^3S" if sp == "S" else "2^3P"
    for k in ("l0", "l1"):
        r = H1_IN[(k, key)]
        P[k] = (mp.mpf(r["value"]), hu_digits(r["value"]))
    return pts, P


def delta0(sp):
    return mp.mpf(9) / 8 if sp == "S" else mp.mpf(1)


# ---------------------------------------------------------------------------------------------
# PLAN.md section 2: the alpha-expansion coefficients per contribution.


def centroid(state, v, k):
    """(2J+1)-weighted mean over 2^3P_0,1,2 of Table 5's coefficient k (the own state's value is v[k])."""
    get = lambda J: v[k] if J == state[-1] else v[f"{k}(P{J})"]
    return (get("0") + 3 * get("1") + 5 * get("2")) / 9


def split(state, P, conv="P-N", c71N=0):
    """Per-group coefficients {g: {a51, a50, a60, c72, c71, c81}} for groups SE, VP, N, R, TOT.
    The sums over SE + VP + N equal the published totals exactly (by construction)."""
    v = {k: P[k][0] for k in P}
    sp = R2.STATES[state]["sp"]
    d1, d0 = v["delta1"], delta0(sp)
    pi, ln2 = mp.pi, mp.log(2)
    a51, a50, a60 = v["a51"], v["a50"], v["a60"]
    c72, c71 = v["c1(7,2)"], v["c1(7,1)"]
    c81 = R2.c81_factor() * d1
    if sp == "S":
        fs5 = fs6 = mp.mpf(0)
    else:
        fs5 = a50 - centroid(state, v, "a50")
        fs6 = a60 - centroid(state, v, "a60")
    se50 = 4 / (3 * pi) * ((mp.mpf(5) / 6 - v["l0"]) * d1 - v["l1"] * d0) + fs5
    vp50 = -4 * d1 / (15 * pi)
    se60 = (mp.mpf(139) / 32 - 2 * ln2) * d1 + (fs6 if conv == "P-R" else 0)
    vp60 = mp.mpf(5) / 48 * d1
    vp71 = -2 * d1 / (15 * pi)
    out = {
        "SE": dict(a51=a51, a50=se50, a60=se60, c72=c72, c71=c71 - vp71 - c71N, c81=c81),
        "VP": dict(a51=mp.mpf(0), a50=vp50, a60=vp60, c72=mp.mpf(0), c71=vp71, c81=mp.mpf(0)),
        "N": dict(a51=mp.mpf(0), a50=a50 - se50 - vp50, a60=a60 - se60 - vp60, c72=mp.mpf(0),
                  c71=mp.mpf(c71N), c81=mp.mpf(0)),
    }
    out["R"] = {k: out["SE"][k] + out["VP"][k] for k in out["SE"]}
    out["TOT"] = {k: out["R"][k] + out["N"][k] for k in out["SE"]}
    return out, dict(fs5=fs5, fs6=fs6)


# Which alpha^7 logs of each group are known (PLAN.md section 2): c71 is known for VP and TOT only.
C71_KNOWN = {"SE": False, "VP": True, "N": False, "R": False, "TOT": True}


def points(state, pts, P, alpha, eh, conv="P-N", c71N=0):
    """Per point and group: raw G, its uncertainty, and the remainders used by the tests."""
    sp_coef, fs = split(state, P, conv, c71N)
    a20, a40 = P["a20"][0], P["a40"][0]
    rows = []
    for p in pts:
        x = p["z"] * alpha
        L = mp.log(1 / x**2)
        g2ph = (p["e2ph"] / eh - a20 - x**2 * a40) / x**3          # YPP22a eq1
        G = {"SE": p["se"], "VP": p["vp"], "N": g2ph}
        U = {"SE": p["u_se"], "VP": p["h_vp"], "N": p["u_2ph"] / (eh * x**3)}
        G["R"], U["R"] = G["SE"] + G["VP"], U["SE"] + U["VP"]
        G["TOT"], U["TOT"] = G["R"] + G["N"], U["R"] + U["N"]
        row = dict(z=p["z"], x=x, L=L, G=G, U=U, y5={}, y6={}, y6c={}, g7={}, gnlog={})
        for g in GROUPS:
            c = sp_coef[g]
            row["y5"][g] = G[g] - c["a51"] * L                                  # D5 data
            # PLAN.md section 3: subtract the known alpha^7 logs x (c72 L^2 + c71 L) only.
            y6 = (G[g] - c["a51"] * L - c["a50"]) / x - x * c["c72"] * L**2
            if C71_KNOWN[g]:
                y6 -= x * c["c71"] * L
            row["y6"][g] = y6                                                   # D6 data (plan)
            # Addition beyond the plan (labelled in the output): also subtract the alpha^8 log x^2 c81 L.
            row["y6c"][g] = y6 - x**2 * c["c81"] * L
            g7 = (G[g] - c["a51"] * L - c["a50"] - x * c["a60"]) / x**2           # YPP22a eq4
            row["g7"][g] = g7
            row["gnlog"][g] = g7 - c["c72"] * L**2 - c["c71"] * L - c["c81"] * x * L   # YPP23 eq:ma7nlog
        rows.append(row)
    return rows, sp_coef, fs


# ---------------------------------------------------------------------------------------------
# Fits


def L_(x):
    return mp.log(1 / x**2)


POLY = {k: [(lambda n: (lambda x: x**n))(n) for n in range(k + 1)] for k in range(1, 5)}
FORMS5 = {"F1": POLY[1], "F2": POLY[2], "F3": POLY[3]}
FORMS6_KNOWN = {"F1": POLY[1], "F2": POLY[2], "F3": POLY[3]}
_xL = lambda x: x * L_(x)
FORMS6_FREE = {"H1": [POLY[1][0], _xL, POLY[1][1]],
               "H2": [POLY[2][0], _xL, POLY[2][1], POLY[2][2]],
               "H3": [POLY[3][0], _xL, POLY[3][1], POLY[3][2], POLY[3][3]]}
FORMS7 = dict(R2.BASIS)                                   # F1-F4, G1, G2 as R2
FORMS7["CR1-F1"] = POLY[1] + [_xL]                        # c1^(8,1) released
FORMS7["CR1-F2"] = POLY[2] + [_xL]
FORMS7["CR1-F3"] = POLY[3] + [_xL]
FORMS7["CR2-F1"] = POLY[1] + [L_]                         # c1^(7,1) released
FORMS7["CR2-F2"] = POLY[2] + [L_]
FORMS7["CR2-F3"] = POLY[3] + [L_]
LOWER = {"F2": "F1", "F3": "F2", "F4": "F3", "H2": "H1", "H3": "H2",
         "CR1-F2": "CR1-F1", "CR1-F3": "CR1-F2", "CR2-F2": "CR2-F1", "CR2-F3": "CR2-F2",
         "JF-F2": "JF-F1", "JF-F3": "JF-F2"}
HIGHER = {v: k for k, v in LOWER.items()}


def fit(xs, ys, us, funcs):
    b, C, chi2 = R2.wls(xs, ys, us, funcs)
    c = C[0]
    return dict(b=b, b0=b[0], c=c, chi2=chi2, dof=len(xs) - len(funcs),
                u_data=sum(abs(ci) * ui for ci, ui in zip(c, us)),
                sigma=mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c, us))),
                last=b[-1], last_u=sum(abs(ci) * ui for ci, ui in zip(C[-1], us)),
                last_sigma=mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(C[-1], us))))


def sel(rows, rng):
    return [r for r in rows if r["z"] <= RANGES[rng]]


def joint_fit(rows, rng, deg):
    """JF: y_R = pR(x) - beta L and y_N = pN(x) + beta L, fitted together (WLS, independent
    errors u_R and u_N); returns b0 = pR(0) + pN(0) and the linear weights on the stacked data."""
    s = sel(rows, rng)
    n, m = len(s), deg + 1
    npar = 2 * m + 1
    A = mp.matrix(2 * n, npar)
    ys, us = [], []
    for i, r in enumerate(s):
        x, L = r["x"], r["L"]
        uR, uN = r["U"]["R"] / x**2, r["U"]["N"] / x**2
        for k in range(m):
            A[i, k] = x**k / uR
            A[n + i, m + k] = x**k / uN
        A[i, 2 * m] = -L / uR
        A[n + i, 2 * m] = L / uN
        ys.append(r["gnlog"]["R"]); us.append(uR)
    for r in s:
        ys.append(r["gnlog"]["N"]); us.append(r["U"]["N"] / r["x"] ** 2)
    Minv = (A.T * A) ** -1
    C = [[sum(Minv[k, j] * A[i, j] for j in range(npar)) / us[i] for i in range(2 * n)]
         for k in range(npar)]
    b = [sum(C[k][i] * ys[i] for i in range(2 * n)) for k in range(npar)]
    c0 = [C[0][i] + C[m][i] for i in range(2 * n)]
    b0 = b[0] + b[m]
    chi2 = sum((sum(A[i, k] * b[k] for k in range(npar)) - ys[i] / us[i]) ** 2 for i in range(2 * n))
    cb = C[2 * m]
    return dict(b0=b0, b0R=b[0], b0N=b[m], beta=b[2 * m],
                beta_u=sum(abs(ci) * ui for ci, ui in zip(cb, us)),
                beta_sigma=mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(cb, us))), c=c0, cR=[C[0][i] for i in range(2 * n)],
                cN=[C[m][i] for i in range(2 * n)], chi2=chi2, dof=2 * n - npar,
                u_data=sum(abs(ci) * ui for ci, ui in zip(c0, us)),
                sigma=mp.sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c0, us))))


# ---------------------------------------------------------------------------------------------
# One test (data builder -> fits on all ranges/forms -> u_coef by perturbing each coefficient)


def run_test(state, pts, P, alpha, eh, kind, group, forms, conv="P-N", c71N=0):
    """kind: 'y5', 'y6' or 'gnlog'. Returns {(range, form): fit dict + u_coef}."""
    rows, coefs, _ = points(state, pts, P, alpha, eh, conv, c71N)
    scale = {"y5": lambda r: 1, "y6": lambda r: 1 / r["x"], "y6c": lambda r: 1 / r["x"],
             "gnlog": lambda r: 1 / r["x"] ** 2}[kind]
    base = {}
    for rng in RANGES:
        s = sel(rows, rng)
        xs = [r["x"] for r in s]
        us = [r["U"][group] * scale(r) for r in s]
        for fname, funcs in forms.items():
            if len(xs) - len(funcs) < 1:
                continue
            ys = [r[kind][group] for r in s]
            base[(rng, fname)] = fit(xs, ys, us, funcs)
    # u_coef: perturb each published coefficient by its h; b0 is linear in the data.
    pert = {}
    for k, (val, h) in P.items():
        if h == 0:
            continue
        P2 = dict(P)
        P2[k] = (val + h, h)
        rows2, coefs2, _ = points(state, pts, P2, alpha, eh, conv, c71N)
        pert[k] = (rows2, coefs2)
    for (rng, fname), f in base.items():
        f["u_coef"] = mp.mpf(0)
        f["per_coef"] = {}
        for k, (rows2, coefs2) in pert.items():
            s2 = sel(rows2, rng)
            b0_2 = sum(ci * r[kind][group] for ci, r in zip(f["c"], s2))
            t_old = target_of(kind, coefs, group)
            t_new = target_of(kind, coefs2, group)
            d = abs((b0_2 - t_new) - (f["b0"] - t_old))
            f["per_coef"][k] = d
            f["u_coef"] += d
    return base, coefs


def target_of(kind, coefs, group):
    if kind == "y5":
        return coefs[group]["a50"]
    if kind in ("y6", "y6c"):
        return coefs[group]["a60"]
    return mp.mpf(0)                       # alpha^7: target handled separately (total only)


def rule_values(fits, primary, D, uT=0):
    """U and verdict under rule R2 and rule ALT for the primary variant (PLAN.md section 5)."""
    rng, form = primary
    f = fits[primary]
    lo, hi = fits.get((rng, LOWER.get(form))), fits.get((rng, HIGHER.get(form)))
    out = {}
    if lo is not None:
        um = 2 * abs(f["b0"] - lo["b0"])
        U = f["u_data"] + f["u_coef"] + um + uT
        out["R2"] = dict(u_data=f["u_data"], u_coef=f["u_coef"], u_model=um, u_T=uT, U=U,
                         verdict=R2.verdict(D, U))
    if hi is not None:
        um = abs(hi["b0"] - f["b0"])
        U = mp.sqrt(f["sigma"] ** 2 + um**2) + f["u_coef"] + uT
        out["ALT"] = dict(sigma=f["sigma"], u_coef=f["u_coef"], u_model=um, u_T=uT, U=U,
                          verdict=R2.verdict(D, U))
    return out


# ---------------------------------------------------------------------------------------------
# Main analysis at one precision


def analyse(dps):
    mp.mp.dps = dps
    alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"])
    eh = mp.mpf(R2.E_H_EV)
    res = {"checks": {}, "states": {}}
    for state in STATES:
        sp = R2.STATES[state]["sp"]
        pts, P = params(state)
        st = {}
        # --- checks of the split (PLAN.md section 2)
        v = {k: P[k][0] for k in P}
        coefs, fs = split(state, P)
        chk = {}
        chk["a51 - 4 delta1/(3 pi)"] = v["a51"] - 4 * v["delta1"] / (3 * mp.pi)
        chk["rounding allowance for a51 check"] = P["a51"][1] + 4 * P["delta1"][1] / (3 * mp.pi)
        chk["a72 + delta1/pi (YPP22a eq6)"] = v["a72"] + v["delta1"] / mp.pi
        chk["(4/3)(19/30) - (10/9 - 4/15)"] = mp.mpf(4) / 3 * mp.mpf(19) / 30 - (mp.mpf(10) / 9 - mp.mpf(4) / 15)
        chk["427/96 - (139/32 + 5/48)"] = mp.mpf(427) / 96 - (mp.mpf(139) / 32 + mp.mpf(5) / 48)
        chk["c81/delta1 - (427/96 - 2 ln2)/2"] = R2.c81_factor() - (mp.mpf(427) / 96 - 2 * mp.log(2)) / 2
        # l0 from YPP19's A40 values: ln k0(nl) from A40 = -4/3 ln k0 + 10/9 delta_l0 - 1/(2 kappa (2l+1))
        lk1s = (mp.mpf(10) / 9 - mp.mpf(H1_IN[("A40", "1S")]["value"])) * 3 / 4
        lk2s = (mp.mpf(10) / 9 - mp.mpf(H1_IN[("A40", "2S")]["value"])) * 3 / 4
        lk2p = (-mp.mpf(1) / 6 - mp.mpf(H1_IN[("A40", "2P1/2")]["value"])) * 3 / 4
        l0_h = (lk1s + lk2s / 8) / (mp.mpf(9) / 8) if sp == "S" else lk1s + lk2p / 8
        chk["l0 - l0 from YPP19 A40 (density-weighted hydrogenic Bethe logs)"] = v["l0"] - l0_h
        if sp == "P":
            get = lambda J: v["a50"] if J == state[-1] else v[f"a50(P{J})"]
            chk["sum over J of (2J+1) fs5 (must be 0)"] = sum(
                (2 * int(J) + 1) * (get(J) - centroid(state, v, "a50")) for J in "012")
        for k in ("a51", "a50", "a60", "c72", "c71", "c81"):
            chk[f"sum of split {k} - total"] = (coefs["SE"][k] + coefs["VP"][k] + coefs["N"][k]
                                               - coefs["TOT"][k])
        chk["TOT c71 - YPP23 c1(7,1)"] = coefs["TOT"]["c71"] - v["c1(7,1)"]
        res["checks"][state] = chk
        st["split"] = {conv: split(state, P, conv)[0] for conv in CONVENTIONS}
        st["fs"] = fs
        st["delta1"] = v["delta1"]
        # --- section 3: D5 and D6
        st["D5"], st["D6"] = {}, {}
        for g in GROUPS:
            fits, cf = run_test(state, pts, P, alpha, eh, "y5", g, FORMS5)
            tgt = cf[g]["a50"]
            st["D5"][g] = dict(target=tgt, fits={k: dict(f, D=f["b0"] - tgt) for k, f in fits.items()},
                               rules=rule_values(fits, ("A", "F2"), fits[("A", "F2")]["b0"] - tgt))
        for conv, kind in ([("P-N", "y6"), ("P-N+c81", "y6c")] if sp == "S" else
                           [("P-N", "y6"), ("P-R", "y6"), ("P-N+c81", "y6c")]):
            st["D6"][conv] = {}
            for g in GROUPS:
                forms = FORMS6_KNOWN if C71_KNOWN[g] else FORMS6_FREE
                prim = ("A", "F2") if C71_KNOWN[g] else ("A", "H2")
                fits, cf = run_test(state, pts, P, alpha, eh, kind, g, forms, conv.split("+")[0])
                tgt = cf[g]["a60"]
                st["D6"][conv][g] = dict(target=tgt, primary=prim,
                                         fits={k: dict(f, D=f["b0"] - tgt) for k, f in fits.items()},
                                         rules=rule_values(fits, prim, fits[prim]["b0"] - tgt))
        # --- section 4: alpha^7 total (CR0, CR1, CR2)
        c70, two_loop, T, uT = R2.target(P, sp)
        fits, _ = run_test(state, pts, P, alpha, eh, "gnlog", "TOT", FORMS7)
        a7 = dict(T=T, u_T=uT, fits={k: dict(f, D=f["b0"] - T) for k, f in fits.items()}, rules={})
        for prim in (("A", "F2"), ("A", "CR1-F2"), ("A", "CR2-F2")):
            a7["rules"][prim[1]] = rule_values(fits, prim, fits[prim]["b0"] - T, uT)
        # JF (independent errors by construction; rules use its own weights)
        rows, _, _ = points(state, pts, P, alpha, eh)
        jf = {}
        for rng in RANGES:
            for deg in (1, 2, 3):
                if 2 * len(sel(rows, rng)) - (2 * deg + 3) >= 1:
                    jf[(rng, f"JF-F{deg}")] = joint_fit(rows, rng, deg)
        # u_coef for JF: perturb coefficients
        for key, f in jf.items():
            f["u_coef"] = mp.mpf(0)
            for k, (val, h) in P.items():
                if h == 0:
                    continue
                P2 = dict(P); P2[k] = (val + h, h)
                rows2, _, _ = points(state, pts, P2, alpha, eh)
                s2 = sel(rows2, key[0])
                y2 = [r["gnlog"]["R"] for r in s2] + [r["gnlog"]["N"] for r in s2]
                f["u_coef"] += abs(sum(ci * yi for ci, yi in zip(f["c"], y2)) - f["b0"])
            f["D"] = f["b0"] - T
        a7["JF"] = jf
        if sp == "P":   # JF under convention P-R (reported; PLAN.md runs JF under the primary P-N)
            rows_pr, _, _ = points(state, pts, P, alpha, eh, "P-R")
            a7["JF_PR"] = {("A", f"JF-F{d}"): joint_fit(rows_pr, "A", d) for d in (1, 2, 3)}
            for v in a7["JF_PR"].values():
                v["D"] = v["b0"] - T
        a7["rules"]["JF-F2"] = rule_values(jf, ("A", "JF-F2"), jf[("A", "JF-F2")]["b0"] - T, uT)
        # decomposition of the total fit (same weights) into SE, VP, N, R
        dec = {}
        for conv in (["P-N"] if sp == "S" else ["P-N", "P-R"]):
            rows_c, _, _ = points(state, pts, P, alpha, eh, conv)
            for rng in RANGES:
                s = sel(rows_c, rng)
                for form in ("F1", "F2", "F3"):
                    c = fits[(rng, form)]["c"]
                    d = {g: sum(ci * r["gnlog"][g] for ci, r in zip(c, s)) for g in GROUPS}
                    d["dc71N"] = -sum(ci * r["L"] for ci, r in zip(c, s))    # d b0_N / d c71_N
                    d["dfs6"] = sum(ci / r["x"] for ci, r in zip(c, s))       # d b0_N / d(fs6 moved N->SE)
                    dec[(conv, rng, form)] = d
        a7["decomp"] = dec
        # own-weight per-group fits (secondary): R, N, VP under K0, P-N
        own = {}
        for g in ("R", "N", "VP", "SE"):
            fg, _ = run_test(state, pts, P, alpha, eh, "gnlog", g, {k: FORMS7[k] for k in ("F1", "F2", "F3")})
            own[g] = fg
        a7["own"] = own
        st["a7"] = a7
        res["states"][state] = st
    return res


# ---------------------------------------------------------------------------------------------
# Reporting


def f(v, n=4):
    return mp.nstr(v, n, min_fixed=-6, max_fixed=6) if v is not None else "—"


def fx(v, nd=4):
    """Fixed decimals."""
    return f"{float(v):+.{nd}f}"


def flatten(obj, path=""):
    out = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            key = "|".join(map(str, k)) if isinstance(k, tuple) else str(k)
            out.update(flatten(v, f"{path}/{key}" if path else key))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            out.update(flatten(v, f"{path}[{i}]"))
    elif isinstance(obj, mp.mpf):
        out[path] = obj
    return out


def joint(res, getter):
    vals = [getter(res["states"][s]) for s in STATES]
    return sum(vals) / len(vals)


def report(res, res80):
    o = []
    w = o.append
    w("H1: per-contribution analysis of the 1/Z^1 all-order comparison (exploratory, D-003)")
    w("Plan: helium/allorder-crosscheck/h1/PLAN.md (commit a28b8e5). Units: G in m alpha^2 (Z alpha)^3;")
    w("alpha^5/alpha^6 coefficients in the same units; alpha^7 quantities in m alpha^2 (Z alpha)^5.")
    w("Groups: SE (Table 1), VP (Table 2), N = two-photon exchange (Table 3 via eq1), R = SE + VP, TOT.")
    w("Every number is an estimate (published error estimates propagated); mpmath 50 digits.")
    w("")
    w("1. Checks of the split (PLAN.md section 2)")
    for s in STATES:
        w(f"  {s}")
        for k, v in res["checks"][s].items():
            w(f"    {k:66s} {f(v, 3)}")
    w("")
    w("2. Split coefficients per group (convention K0: c71_N = 0; P states P-N and P-R)")
    for s in STATES:
        st = res["states"][s]
        w(f"  {s}   fs5 = {f(st['fs']['fs5'], 7)}   fs6 = {f(st['fs']['fs6'], 5)}")
        for conv, sc in st["split"].items():
            if R2.STATES[s]["sp"] == "S" and conv == "P-R":
                continue
            w(f"    [{conv}] {'group':4s} {'a51':>11s} {'a50':>11s} {'a60':>9s} {'c72':>9s} {'c71':>9s} {'c81':>9s}")
            for g in GROUPS:
                c = sc[g]
                w(f"    [{conv}] {g:4s} " + " ".join(f"{float(c[k]):+11.7f}" if k in ("a51", "a50") else f"{float(c[k]):+9.5f}"
                                                for k in ("a51", "a50", "a60", "c72", "c71", "c81")))
    w("")
    w("3. Lower-order tests per group. D = b0 - target. Primary: range A, F2 (D5; D6 for VP, TOT) or H2 (D6 for SE, N, R).")
    w("   Rule R2: U = u_data + u_coef + 2|b0(primary) - b0(one degree lower)|.")
    w("   Rule ALT: U = sqrt(sigma^2 + |b0(one degree higher) - b0(primary)|^2) + u_coef.")
    w("   D6 data as PLAN.md section 3 (known alpha^7 logs subtracted). [P-N+c81] is an ADDITION beyond the plan:")
    w("   the alpha^8 log x^2 c1^(8,1) L (all assigned to SE) is subtracted as well.")
    for test in ("D5", "D6"):
        w(f"  {test}")
        for s in STATES:
            st = res["states"][s]
            blocks = [("", st["D5"])] if test == "D5" else [(f"[{c}] ", st["D6"][c]) for c in st["D6"]]
            for tag, blk in blocks:
                for g in GROUPS:
                    t = blk[g]
                    prim = t.get("primary", ("A", "F2"))
                    fp = t["fits"][prim]
                    r2r, alt = t["rules"].get("R2"), t["rules"].get("ALT")
                    w(f"    {s} {tag}{g:3s} target {fx(t['target'], 5)}  b0 {fx(fp['b0'], 5)}  D {fx(fp['D'], 5)}"
                      f"  | R2: U {fx(r2r['U'], 5)} {r2r['verdict']:10s} | ALT: U {fx(alt['U'], 5)} {alt['verdict']}")
        w("    all variants (D by range and form):")
        for s in STATES:
            st = res["states"][s]
            blocks = [("", st["D5"])] if test == "D5" else [(f"[{c}] ", st["D6"][c]) for c in st["D6"]]
            for tag, blk in blocks:
                for g in GROUPS:
                    t = blk[g]
                    items = sorted(t["fits"].items())
                    w(f"      {s} {tag}{g:3s} " + "  ".join(f"{k[0]}-{k[1]} {fx(v['D'], 4)}({f(v['u_data'], 2)})" for k, v in items))
    w("")
    w("4. alpha^7, total, every known coefficient fixed (CR0 = R2's G_nlog) and released (CR1: c1^(8,1); CR2: c1^(7,1))")
    for s in STATES:
        a7 = res["states"][s]["a7"]
        w(f"  {s}: T = {fx(a7['T'], 6)} (u_T {f(a7['u_T'], 2)})")
        for k, v in sorted(a7["fits"].items()):
            w(f"    {k[0]}-{k[1]:7s} b0 {fx(v['b0'])}  D {fx(v['D'])}  u_data {f(v['u_data'], 3)}  sigma {f(v['sigma'], 3)}"
              f"  u_coef {f(v['u_coef'], 2)}  chi2/dof {f(v['chi2'], 3)}/{v['dof']}")
        for k, v in sorted(a7["JF"].items()):
            w(f"    {k[0]}-{k[1]:7s} b0 {fx(v['b0'])}  D {fx(v['D'])}  u_data {f(v['u_data'], 3)}  sigma {f(v['sigma'], 3)}"
              f"  u_coef {f(v['u_coef'], 2)}  chi2/dof {f(v['chi2'], 3)}/{v['dof']}  [b0_R {fx(v['b0R'])}, b0_N {fx(v['b0N'])},"
              f" c71_N {fx(v['beta'])} [= -beta of PLAN.md] (u_data {f(v['beta_u'], 2)}, sigma {f(v['beta_sigma'], 2)})]")
    for s in STATES:
        a7 = res["states"][s]["a7"]
        if "JF_PR" in a7:
            w(f"  {s} JF under convention P-R (fs6 -> SE): " + "  ".join(
                f"A-{k[1]} D {fx(v['D'])} (c71_N {fx(v['beta'], 3)})" for k, v in sorted(a7["JF_PR"].items())))
    w("  Released coefficients: fitted extra term (CR1: extra x L coefficient on top of c1^(8,1); CR2: extra L")
    w("  coefficient on top of c1^(7,1)), with u_data (linear) and sigma (quadrature)")
    for s in STATES:
        a7 = res["states"][s]["a7"]
        w(f"  {s}: " + "  ".join(f"{k[0]}-{k[1]} {fx(v['last'], 3)} ({f(v['last_u'], 2)}, {f(v['last_sigma'], 2)})"
                                 for k, v in sorted(a7["fits"].items()) if k[1].startswith("CR") and k[0] in "AB"))
    w("")
    w("5. alpha^7 verdicts (primary range A). D, U and verdict under rule R2 and rule ALT")
    for prim in ("F2", "CR1-F2", "CR2-F2", "JF-F2"):
        w(f"  {prim}")
        for s in STATES:
            a7 = res["states"][s]["a7"]
            fp = a7["JF"][("A", prim)] if prim.startswith("JF") else a7["fits"][("A", prim)]
            r = a7["rules"][prim]
            w(f"    {s}: D {fx(fp['D'])} | R2: u_data {f(r['R2']['u_data'], 3)} u_coef {f(r['R2']['u_coef'], 2)} u_model {f(r['R2']['u_model'], 3)}"
              f" U {fx(r['R2']['U'])} {r['R2']['verdict']:10s} | ALT: sigma {f(r['ALT']['sigma'], 3)} u_model {f(r['ALT']['u_model'], 3)}"
              f" U {fx(r['ALT']['U'])} {r['ALT']['verdict']}")
        for rule in ("R2", "ALT"):
            Dm = joint(res, lambda st: (st["a7"]["JF"][("A", prim)] if prim.startswith("JF") else st["a7"]["fits"][("A", prim)])["D"])
            Um = joint(res, lambda st: st["a7"]["rules"][prim][rule]["U"])
            w(f"    joint ({rule}): mean D {fx(Dm)}  mean U {fx(Um)}  verdict {R2.verdict(Dm, Um)}")
    w("")
    w("6. Decomposition of the total fit's b0 (same weights as the total fit) into groups; K0 (c71_N = 0)")
    w("   d/dc71_N: change of b0_N per unit c71_N (b0_R changes by the opposite amount; the total is unchanged).")
    w("   d/dfs6: derivative of b0_N per unit of fs6 moved from N to SE, sum_i c_i/x_i (P states; not used for 2^3S, where fs6 = 0).")
    for s in STATES:
        dec = res["states"][s]["a7"]["decomp"]
        for (conv, rng, form), d in sorted(dec.items()):
            if rng != "A":
                continue
            w(f"  {s} [{conv}] A-{form}: SE {fx(d['SE'])} VP {fx(d['VP'])} N {fx(d['N'])} | R {fx(d['R'])} TOT {fx(d['TOT'])}"
              f" | d/dc71_N {fx(d['dc71N'], 3)} d/dfs6 {fx(d['dfs6'], 3)}")
        for conv in sorted({k[0] for k in dec}):
            d1, d2, d3 = (dec[(conv, "A", F)] for F in ("F1", "F2", "F3"))
            for name, (p, q) in (("F2-F1", (d2, d1)), ("F3-F2", (d3, d2))):
                tot = p["TOT"] - q["TOT"]
                w(f"    [{conv}] step {name}: TOT {fx(tot)} = R {fx(p['R'] - q['R'])} (SE {fx(p['SE'] - q['SE'])}, VP {fx(p['VP'] - q['VP'])})"
                  f" + N {fx(p['N'] - q['N'])};  d(step_N)/dc71_N {fx(p['dc71N'] - q['dc71N'], 3)}  d(step_N)/dfs6 {fx(p['dfs6'] - q['dfs6'], 3)}")
    w("")
    w("7. Own-weight fits per group (secondary; K0, P-N): b0 (u_data) for A-F1, A-F2, A-F3")
    for s in STATES:
        own = res["states"][s]["a7"]["own"]
        for g in ("SE", "VP", "R", "N"):
            w(f"  {s} {g:2s} " + "  ".join(f"A-{F} {fx(own[g][('A', F)]['b0'])} ({f(own[g][('A', F)]['u_data'], 3)}) chi2 {f(own[g][('A', F)]['chi2'], 3)}"
                                         for F in ("F1", "F2", "F3")))
    w("")
    w("8. State pattern (PLAN.md 6.2c), primary CR0 A-F2: compare D(2^3P_J) with D(2^3S) x r")
    d1S, d1P = res["states"]["2^3S_1"]["delta1"], res["states"]["2^3P_0"]["delta1"]
    ratio = d1S / d1P
    w(f"  delta1-scaled hypothesis: r = delta1(P)/delta1(S) = {f(1 / ratio, 5)} (S/P = {f(ratio, 4)}); state-independent: r = 1")
    aS = res["states"]["2^3S_1"]["a7"]
    for s in ("2^3P_0", "2^3P_2"):
        aP = res["states"][s]["a7"]
        for rule in ("R2", "ALT"):
            DS, US = aS["fits"][("A", "F2")]["D"], aS["rules"]["F2"][rule]["U"]
            DP, UP = aP["fits"][("A", "F2")]["D"], aP["rules"]["F2"][rule]["U"]
            for name, r in (("delta1-scaled", 1 / ratio), ("state-independent", mp.mpf(1))):
                dev = DP - r * DS
                w(f"  {s} [{rule}] {name:17s}: D_P - r D_S = {fx(dev)}  against U_P + r U_S = {fx(UP + r * US)}")
    for s in ("2^3P_0", "2^3P_2"):
        DS = aS["fits"][("A", "F2")]["D"]
        DP = res["states"][s]["a7"]["fits"][("A", "F2")]["D"]
        w(f"  observed ratio D(2^3S_1)/D({s}) = {f(DS / DP, 4)} (delta1-scaled: {f(ratio, 4)}; state-independent: 1)")
    w("")
    w("9. Descriptive, added after the results were seen (changes no verdict): convergence of the degree sequence")
    w("   on range A, which rule ALT assumes, and rule ALT applied with F3 instead of F2 as primary")
    for s in STATES:
        a7 = res["states"][s]["a7"]
        b = {F: a7["fits"][("A", F)]["b0"] for F in ("F1", "F2", "F3", "F4")}
        f3, f4 = a7["fits"][("A", "F3")], a7["fits"][("A", "F4")]
        D3 = f3["D"]
        U3 = mp.sqrt(f3["sigma"] ** 2 + (f4["b0"] - f3["b0"]) ** 2) + f3["u_coef"] + a7["u_T"]
        w(f"  {s}: steps F2-F1 {fx(b['F2'] - b['F1'])}, F3-F2 {fx(b['F3'] - b['F2'])}, F4-F3 {fx(b['F4'] - b['F3'])};"
          f"  ALT with F3 primary: D {fx(D3)} U {fx(U3)} |D|/U {f(abs(D3) / U3, 3)} {R2.verdict(D3, U3)}")
    w("")
    w("10. Precision: 50 against 80 digits")
    a, b = flatten(res), flatten(res80)
    worst = max(abs(a[k] - b[k]) / max(1, abs(b[k])) for k in a)
    w(f"  {len(a)} numbers; largest relative difference {f(worst, 3)} (limit 1e-20): {'OK' if worst <= mp.mpf('1e-20') else 'FAIL'}")
    return "\n".join(o) + "\n", worst


def to_json(res):
    return {k: mp.nstr(v, 25) for k, v in flatten(res).items()
            if not any(t in k for t in ("/c[", "/cR[", "/cN[", "/b[", "per_coef"))}


def main(outdir=HERE):
    res80 = analyse(DPS_CHECK)
    res = analyse(DPS_MAIN)
    text, worst = report(res, res80)
    (pathlib.Path(outdir) / "h1_output.txt").write_text(text)
    (pathlib.Path(outdir) / "h1_results.json").write_text(json.dumps(to_json(res), indent=1, sort_keys=True) + "\n")
    sys.stdout.write(text)
    return res, worst


if __name__ == "__main__":
    main()
